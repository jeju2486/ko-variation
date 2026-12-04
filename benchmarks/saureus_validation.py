"""Run the S. aureus validation benchmark on Zoo-Ardbeg and export AF3 inputs."""
import argparse
from contextlib import closing
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import subprocess

from threadpoolctl import threadpool_limits
from ko_variation.discovery_store import digest
from .saureus_validation_pool import audit_typing, original_panaroo, prepare, prepare_inputs, save_json, write_table
from .saureus_validation_evidence import (LITERATURE_ALIAS_COLUMNS, MUTATION_FIELDS, REG_FIELDS,
                                          download_intact_sources, download_pdb_source, score_evidence,
                                          search_literature, validate_intact)
from .saureus_validation_mrsa252 import mrsa252_sources, validate_mrsa252
from .saureus_validation_string import string_sources, validate_string
from .saureus_validation_af3_map import (
    MAP_FASTA, audit_af3_coverage, export_af3, inventory_sources, prepare_af3_map, rank_candidates,
)


def parser():
    result = argparse.ArgumentParser(description=__doc__)
    commands = result.add_subparsers(dest="command", required=True)

    def stage(name, help_text):
        command = commands.add_parser(name, help=help_text)
        command.add_argument("--root", type=Path, default=os.environ.get("ROOT"),
                             help="Project root. Path arguments are relative to this root.")
        command.add_argument("--run-dir", type=Path, required=True, help="Separate validation output directory")
        return command

    def inputs(command):
        for field, help_text in (
                ("results", "Discovery results directory (default: kovar_output/saureus/discovery/results)"),
                ("map-dir", "Functional map directory (default: kovar_output/saureus/plots/functional_map)"),
                ("work", "Local copy of the discovery checkpoint (default: results/.kovar_work)"),
                ("fasta", "Retained discovery's sample-ID pseudo-FASTA"),
                ("unitigs", "Original graph unitig ID and DNA sequence file"),
                ("panaroo", "Panaroo gene_presence_absence[_roary].csv"),
                ("gene-data", "Panaroo gene_data.csv")):
            command.add_argument("--"+field, type=Path, help=help_text)

    def af3_map_inputs(command):
        inputs(command)
        command.add_argument("--map-html", type=Path, help="Exported KOVAR HTML (default: map.html in --map-dir)")
        command.add_argument("--annotation", type=Path, help="Map's full locus_to_gene.tsv")
        command.add_argument("--housekeeping", type=Path, help="Reviewed housekeeping TSV")
        command.add_argument("--min-shared-isolates", type=int, default=3,
                             help="Minimum distinct isolates carrying a verified joint protein state")

    stage("templates", "Create empty schemas for reviewed inputs")
    stage("audit-typing", "Explain which unitig witnesses failed typing in a completed preparation")
    c = stage("preflight", "Resolve the Zoo-Ardbeg input directories")
    inputs(c)
    c = stage("prepare", "Construct the blinded validation panel")
    inputs(c)
    for name, help_text in (
            ("annotation", "Existing shared locus_to_gene.tsv covering cases and control proposals"),
            ("reuse-case-annotation", "Existing prepare directory with a verified case annotation cache"),
            ("bakta", "Bakta sample directories"),
            ("gff-dir", "Panaroo input GFFs with embedded DNA if recovery is needed"),
            ("graph-paths", "PAN-GWES graph .paths file"),
            ("edges", "PAN-GWES graph .edges file, needed by some binary versions"),
            ("regulatory-targets", "Independently mapped intergenic targets and variant coordinates"),
            ("gene-context", "Optional gene-level publication counts collected before pair review")):
        c.add_argument("--"+name, type=Path, help=help_text)
    c.add_argument("--unitig-distance", default=os.environ.get("UNITIG_DISTANCE", "unitig_distance"),
                   help="PAN-GWES executable or path")
    c.add_argument("--pyseer-python", default=os.environ.get("PYSEER_PYTHON"), help="Pyseer Python executable")
    c.add_argument("--controls", type=int, default=3)
    c.add_argument("--draws-per-endpoint", type=int, default=64)
    c.add_argument("--witnesses-per-case", type=int, default=0,
                   help="Limit saved witnesses examined by unitig ID. Zero examines all.")
    c.add_argument("--case-limit", type=int, default=0,
                   help="Seeded sample size among eligible allele-resolved gene pairs. Zero uses all.")
    c.add_argument("--replace-pilot", action="store_true",
                   help="Replace an existing prepared pilot in place before dependent stages have started.")
    c.add_argument("--seed", type=int, default=42)
    c.add_argument("--nearby-bp", type=int, default=500)
    c.add_argument("--threads", type=int, default=4)
    c.add_argument("--distance-memory-mb", type=int, default=2000)
    c.add_argument("--distal-bp", type=int, help="Discovery cutoff when absent from existing metadata")
    c.add_argument("--kmer-length", type=int, help="Discovery graph k-mer size when absent from existing metadata")
    c.add_argument("--frequency-caliper", type=float, default=0.05)
    c.add_argument("--gene-frequency-caliper", type=float, default=0.10)
    c.add_argument("--lineage-caliper", type=float, default=0.30)
    c.add_argument("--connected-caliper", type=float, default=0.25)
    c.add_argument("--distance-ratio", type=float, default=4)
    c.add_argument("--opportunity-ratio", type=float, default=8)
    c.add_argument("--publication-ratio", type=float, default=4)

    c = stage("validate-string", "Compare native STRING functional evidence on the prepared panel")
    c.add_argument("--panaroo", type=Path, help="Relocated Panaroo table used for the prepared panel")

    c = stage("search-literature", "Find publications for the blinded matched panel")
    c.add_argument("--aliases", type=Path, help="Optional reviewed gene aliases TSV")
    c.add_argument("--max-hits", type=int, default=50, help="Maximum PubMed-indexed Europe PMC records per pair")

    c = stage("score-evidence", "Match reviewed regulatory evidence to the blinded panel")
    c.add_argument("--regulatory-evidence", type=Path, required=True, help="Frozen reviewed regulatory TSV")
    c.add_argument("--regulatory-release", nargs=2, required=True, metavar=("COLLECTF", "AUREOWIKI"),
                   help="Release/access labels for the frozen CollecTF and AureoWiki sources")

    c = stage("validate-intact", "Match frozen protein evidence and calculate enrichment after review")
    c.add_argument("--preview", action="store_true", help="Generate blinded review files and cohort coverage")
    c.add_argument("--protein-only", action="store_true", help="Run without reviewed regulatory evidence")
    c.add_argument("--fetch", action="store_true", help="Fetch or reuse public IntAct/UniProt snapshots for S. aureus")
    c.add_argument("--intact-mitab", type=Path, help="IntAct/IMEx MITAB 2.6 or 2.7, optionally gzipped")
    c.add_argument("--intact-release")
    coverage = c.add_argument_group("Accession mapping (supply at least one)")
    coverage.add_argument("--accessions", type=Path, help="Reviewed Panaroo gene-to-UniProt mappings TSV")
    coverage.add_argument("--uniprot-proteome", type=Path, help="Frozen UniProt TSV with Entry, Sequence, Organism (ID)")
    c.add_argument("--intact-review", type=Path, help="Completed IntAct hit-review TSV")
    c.add_argument("--intact-mutations", type=Path, help="Normalized IMEx mutations review TSV")
    pdb = c.add_mutually_exclusive_group()
    pdb.add_argument("--pdb", action="store_true", help="Fetch or reuse the public PDBe SIFTS chain mapping")
    pdb.add_argument("--pdb-sifts", type=Path, help="Use a frozen SIFTS pdb_chain_uniprot.tsv[.gz] instead")
    c.add_argument("--pdb-review", type=Path, help="Completed review of experimental PDB assemblies")
    c.add_argument("--taxids", nargs="+",
                   help="Accepted S. aureus NCBI taxids, including any verified strain taxids")

    c = stage("validate-mrsa252", "Match annotated gene names to the published MRSA252 co-complex screen")
    c.add_argument("--panaroo", type=Path, help="Relocated Panaroo table used for the prepared panel")

    c = stage("rank-candidates", "Generate a search queue and freeze reviewed unknown pairs")
    c.add_argument("--housekeeping", type=Path, required=True, help="Reviewed housekeeping cluster list")
    c.add_argument("--prior-search", type=Path, help="Completed prior-interaction search log")
    c.add_argument("--limit", type=int, default=10)

    c = stage("export-af3", "Write a checksummed AlphaFold 3 input archive")
    c.add_argument("--seeds", type=int, nargs="+", default=[19, 43], metavar="SEED")
    c = stage("audit-af3-coverage", "Count verified protein coverage across all named edges")
    af3_map_inputs(c)
    c = stage("prepare-af3-map", "Audit all named map edges and prepare reviewed housekeeping AF3 inputs")
    af3_map_inputs(c)
    c.add_argument("--gene-pair", action="store_true",
                   help="Use verified same-isolate proteins for gene-pair follow-up without requiring cohort-wide allele typing.")
    c.add_argument("--seeds", type=int, nargs="+", default=[19, 43], metavar="SEED")
    return result


def resolve_paths(args):
    args.root = (args.root or Path.cwd()).expanduser().resolve()
    for field, value in vars(args).items():
        if isinstance(value, Path):
            setattr(args, field, (args.root / value.expanduser()).resolve())
    if args.command in {"prepare", "preflight", "prepare-af3-map", "audit-af3-coverage"}:
        args.results = args.results or args.root / "kovar_output/saureus/discovery/results"
        args.map_dir = args.map_dir or args.root / "kovar_output/saureus/plots/functional_map"
        if args.run_dir.is_relative_to(args.results) or args.run_dir.is_relative_to(args.map_dir):
            raise ValueError("Use a run directory separate from the discovery and map inputs")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", args.run_dir.name):
        raise ValueError("Run directory basename must use letters, digits, dot, underscore or hyphen")
    if args.command == "prepare":
        import sys
        if args.bakta and args.gff_dir:
            raise ValueError("Choose --bakta or --gff-dir")
        if args.annotation and args.reuse_case_annotation:
            raise ValueError("Choose --annotation or --reuse-case-annotation")
        if args.reuse_case_annotation and not args.reuse_case_annotation.is_dir():
            raise ValueError(f"Missing prepare directory: {args.reuse_case_annotation}")
        if not args.pyseer_python:
            previous = args.map_dir / "annotation/annotation_summary.json"
            candidates = [args.root / "pyseer_annotation_env/bin/python"]
            if not args.annotation and previous.is_file():
                recorded = json.loads(previous.read_text(encoding="utf-8")).get(
                    "annotation_environment", {}).get("python")
                if recorded and Path(recorded).is_absolute():
                    candidates.insert(0, Path(recorded))
            args.pyseer_python = next((str(p) for p in candidates if os.access(p, os.X_OK)), sys.executable)
        for name in ("unitig_distance", "pyseer_python"):
            value = getattr(args, name)
            if "/" in value or "\\" in value:
                setattr(args, name, str((args.root / value).resolve()))
        for name in ("controls", "draws_per_endpoint", "threads", "distance_memory_mb"):
            if getattr(args, name) < 1:
                raise ValueError(f"--{name.replace('_', '-')} must be positive")
        if min(args.case_limit, args.witnesses_per_case, args.nearby_bp) < 0 or (
                args.distal_bp is not None and args.distal_bp < 0):
            raise ValueError("Case and witness limits and distance thresholds must be nonnegative")
        if args.kmer_length is not None and args.kmer_length <= 0:
            raise ValueError("--kmer-length must be positive")
        for name in ("frequency_caliper", "gene_frequency_caliper", "lineage_caliper", "connected_caliper"):
            value = getattr(args, name)
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"--{name.replace('_', '-')} must be finite and positive")
        for name in ("distance_ratio", "opportunity_ratio", "publication_ratio"):
            value = getattr(args, name)
            if not math.isfinite(value) or value <= 1:
                raise ValueError(f"--{name.replace('_', '-')} must be finite and greater than one")
    if args.command == "search-literature" and not 1 <= args.max_hits <= 1000:
        raise ValueError("--max-hits must be between 1 and 1000")
    if args.command == "rank-candidates" and args.limit < 1:
        raise ValueError("Shortlist limit must be positive")
    if args.command in {"prepare-af3-map", "audit-af3-coverage"}:
        if args.command == "prepare-af3-map" and args.gene_pair and args.housekeeping is None:
            raise ValueError("--gene-pair requires a reviewed --housekeeping TSV")
        if args.housekeeping is not None and not args.housekeeping.is_file():
            raise ValueError(f"--housekeeping needs a completed TSV file, got {args.housekeeping}. "
                             "Check that the shell variable points to the file. Omit the flag for a map audit.")
        if args.min_shared_isolates < 1:
            raise ValueError("--min-shared-isolates must be positive")
    if args.command == "validate-intact":
        if args.preview and (args.intact_review or args.pdb_review):
            raise ValueError("Use --preview to generate the review files before passing reviewed decisions")
        if args.pdb_review and not (args.pdb or args.pdb_sifts):
            raise ValueError("Supply --pdb or --pdb-sifts with --pdb-review")
        if args.fetch:
            if args.intact_mitab or args.intact_release or args.uniprot_proteome or args.taxids:
                raise ValueError("Choose --fetch for a public snapshot or supply your own source files and taxids")
        else:
            if not args.intact_mitab or not args.intact_release:
                raise ValueError("Supply --fetch or both --intact-mitab and --intact-release")
            if not (args.accessions or args.uniprot_proteome):
                raise ValueError("Supply --uniprot-proteome and/or --accessions")
            args.taxids = args.taxids or ["1280"]
            if any(not x.isdigit() or int(x) <= 0 for x in args.taxids):
                raise ValueError("Use positive numeric taxids")


def templates(args):
    folder = args.run_dir / "input_templates"
    folder.mkdir(parents=True, exist_ok=True)
    schemas = {
        "regulatory_evidence.tsv": REG_FIELDS,
        "literature_aliases.tsv": LITERATURE_ALIAS_COLUMNS,
        "regulatory_targets.tsv": ("unitig", "gene", "reference", "contig", "variant_position", "citation"),
        "gene_context.tsv": ("gene", "publication_count"),
        "accessions.tsv": ("gene", "accession", "provenance"),
        "intact_mutations.tsv": MUTATION_FIELDS,
        "housekeeping.tsv": ("gene", "function", "compartment", "citation"),
    }
    for filename, fields in schemas.items():
        path = folder / filename
        if not path.exists():
            write_table(path, fields, ())
    print(folder)


def preflight(args):
    work, fasta, unitigs, panaroo, gene_data = prepare_inputs(args)
    paths = (args.results / "associations.tsv.gz", args.results / "unitigs.tsv.gz",
             args.map_dir / "gene_pair_support.tsv.gz", work, fasta, unitigs, panaroo, gene_data, args.run_dir)
    for path in paths[:3]:
        if not path.is_file():
            raise ValueError(f"Missing {path}")
    print("\n".join(map(str, paths)))


STAGES = {
    "prepare": ("prepare", (), ("prepare_summary.json", "unitig_map.json", "cases.tsv",
                "matched_sets.tsv", "matching_qc.tsv", "matching_balance.tsv", "pair_review.tsv", "pair_support.tsv",
                "same_isolate_proteins.tsv", "unitig_sequence_support.tsv.gz", "gene_protein_hashes.tsv")),
    "validate-string": ("string", ("prepare",), ("identifier_crosswalk.tsv", "pair_coverage.tsv",
                        "coverage_summary.json", "enrichment.tsv", "channel_summary.tsv")),
    "search-literature": ("literature", ("prepare",), ()),
    "score-evidence": ("evidence", ("prepare",), ("regulatory_evidence.tsv", "source_manifest.json")),
    "validate-intact": ("intact", ("prepare", "evidence"), ("evidence_ledger.tsv", "pair_evidence.tsv",
                         "enrichment.tsv", "leave_top_publication_out.tsv", "source_manifest.json",
                         "accession_crosswalk.tsv", "intact_hits.tsv", "intact_pair_coverage.tsv",
                         "preview_summary.json", "evidence_coverage.tsv")),
    "validate-mrsa252": ("mrsa252", ("prepare",), ("gene_name_crosswalk.tsv", "pair_coverage.tsv",
                         "coverage_summary.json", "enrichment.tsv")),
    "rank-candidates": ("candidates", ("prepare", "intact"), ("shortlist.tsv", "candidate_ranking.tsv",
                        "source_manifest.json")),
    "export-af3": ("af3", ("prepare", "candidates"), ("bundle/af3_jobs.tsv", "bundle/manifest.json",
                   "bundle/SHA256SUMS")),
    "prepare-af3-map": ("af3-map", (), ("map_unitig_pairs.tsv.gz", "unitig_typing.tsv", "edge_qc.tsv",
                       "edge_to_job.tsv", "af3_jobs.tsv", "map_af3_summary.json")),
    "audit-af3-coverage": ("af3-coverage", (), ("coverage_summary.json",)),
}


def check_stage(root, name):
    marker = root / name / "complete.json"
    if not marker.is_file():
        raise ValueError(f"Complete the {name} stage first: {marker.parent}")
    for path, checksum in json.loads(marker.read_text(encoding="utf-8"))["outputs"].items():
        source = marker.parent / path
        if not source.is_file() or digest(source) != checksum:
            raise ValueError(f"Changed or missing completed output: {source}")
    return digest(marker)


def allele_pilot_prepared(run):
    summary = run / "prepare/prepare_summary.json"
    return (summary.is_file() and json.loads(summary.read_text(encoding="utf-8")).get("case_selection")
            == "allele_resolved_then_sampled")


def stage_input_paths(args, folder):
    if args.command == "prepare":
        summary = folder / "prepare_summary.json"
        return [Path(source["path"]) for source in json.loads(summary.read_text(encoding="utf-8"))["sources"]]
    return [value for field, value in vars(args).items() if field not in {"root", "run_dir"}
            and isinstance(value, Path)]


def stage_input_digests(args, folder, paths=None):
    files = stage_input_paths(args, folder) if paths is None else paths
    return {str(path): digest(path) for path in sorted(set(files))}


def run_stage(args):
    run = args.run_dir
    name, dependencies, outputs = STAGES[args.command]
    folder = run / name
    folder.mkdir(parents=True, exist_ok=True)
    if args.command == "validate-intact" and (args.preview or args.protein_only):
        dependencies = ("prepare",)
    marker = folder / "complete.json"
    with closing(sqlite3.connect(folder / ".stage.lock.sqlite", timeout=0)) as db:
        try:
            db.execute("BEGIN EXCLUSIVE")
        except sqlite3.OperationalError as error:
            raise ValueError(f"Another process is running {name}: {folder}") from error
        parents = {dep: check_stage(run, dep) for dep in dependencies}
        if "prepare" in dependencies and not allele_pilot_prepared(run):
            raise ValueError("Run prepare --replace-pilot to build the strict allele-resolved panel first")
        if args.command in {"validate-string", "validate-mrsa252"}:
            args.panaroo = original_panaroo(run, args.panaroo)
        if args.command == "validate-string":
            print("[validation] preparing frozen STRING functional evidence", flush=True)
            args.string_manifest = string_sources(run / "evidence_sources/string")
        if args.command == "validate-intact" and args.fetch:
            print("[validation] preparing frozen public IntAct and UniProt snapshots", flush=True)
            args.uniprot_proteome, args.intact_mitab, metadata = download_intact_sources(run / "evidence_sources")
            args.intact_release, args.taxids = metadata["intact_release"], metadata["taxids"]
        inputs = None
        if args.command in {"prepare-af3-map", "audit-af3-coverage"}:
            inputs = inventory_sources(args, coverage=args.command == "audit-af3-coverage")
        if args.command == "validate-intact" and args.pdb:
            print("[validation] preparing frozen public PDBe SIFTS snapshot", flush=True)
            args.pdb_sifts = download_pdb_source(run / "evidence_sources")
        if args.command == "validate-mrsa252":
            print("[validation] preparing frozen MRSA252 study and reference metadata", flush=True)
            args.mrsa252_manifest = mrsa252_sources(run / "evidence_sources/mrsa252")
        arguments = {field: str(value) if isinstance(value, Path) else value for field, value in vars(args).items()
                     if field != "replace_pilot"}
        if marker.is_file():
            existing = json.loads(marker.read_text(encoding="utf-8"))
            previous_arguments = existing["arguments"]
            for field in ("reuse_case_annotation", "protein_only", "pdb", "pdb_sifts", "pdb_review", "gene_pair"):
                if field in arguments and field not in previous_arguments and not arguments[field]:
                    previous_arguments[field] = arguments[field]
            if ((name != "prepare" or allele_pilot_prepared(run))
                    and previous_arguments == arguments and existing["dependencies"] == parents
                    and existing["inputs"] == stage_input_digests(args, folder, inputs)):
                check_stage(run, name)
                if args.command != "prepare-af3-map" or MAP_FASTA in existing["outputs"]:
                    print(f"Reusing verified completed stage: {folder}")
                    return
                print(f"Adding standalone AF3 inputs to the verified run: {folder}")
            elif name != "prepare" or not args.replace_pilot:
                hint = "use --replace-pilot before evidence review, or choose a new run directory" if name == "prepare" else (
                    "use a new run directory")
                raise ValueError(f"Stage {name} is frozen with different inputs; {hint}")
            else:
                downstream = [run / stage for stage, prerequisites, _ in STAGES.values() if prerequisites]
                if started := [p.name for p in downstream if p.exists() and any(p.iterdir())]:
                    raise ValueError("Dependent stages already have outputs. Use a separate run directory: "
                                     + ", ".join(started))
                print(f"Replacing the prepared panel in {folder} with the allele-resolved pilot", flush=True)
                marker.unlink()
                for filename in ("typing_qc.json", "typing_qc.tsv"):
                    (folder / filename).unlink(missing_ok=True)
        if args.command == "prepare":
            with threadpool_limits(limits=1):
                prepare(args, folder)
        elif args.command == "validate-string":
            validate_string(run, folder, args.panaroo, args.string_manifest)
        elif args.command == "search-literature":
            search_literature(args, run, folder)
            return
        elif args.command == "score-evidence":
            score_evidence(args, run, folder)
        elif args.command == "validate-intact":
            if not validate_intact(args, run, folder):
                return
            if args.pdb_sifts:
                outputs = (*outputs, "pdb_hits.tsv")
        elif args.command == "validate-mrsa252":
            validate_mrsa252(run, folder, args.panaroo, args.mrsa252_manifest)
        elif args.command == "rank-candidates":
            if not rank_candidates(args, run, folder):
                return
        elif args.command == "export-af3":
            export_af3(args, run, folder)
            archive = run.name + ".af3-input.tar.gz"
            outputs = (*outputs, archive, archive + ".sha256")
        elif args.command == "audit-af3-coverage":
            audit_af3_coverage(args, folder)
        elif args.command == "prepare-af3-map":
            exported = prepare_af3_map(args, folder, inputs)
            if exported is None:
                print(f"Map audit written to {folder}")
                return
            archive, input_paths = exported
            outputs = (*outputs, MAP_FASTA, *input_paths, archive.name, archive.name + ".sha256")
        save_json(marker, dict(arguments=arguments, dependencies=parents,
                               inputs=stage_input_digests(args, folder, inputs),
                               outputs={path: digest(folder / path) for path in outputs}))
        print(f"Completed {name}: {folder}")


def main(argv=None):
    cli = parser()
    args = cli.parse_args(argv)
    try:
        resolve_paths(args)
        if args.command == "preflight":
            preflight(args)
        elif args.command == "templates":
            templates(args)
        elif args.command == "audit-typing":
            check_stage(args.run_dir, "prepare")
            audit_typing(args.run_dir, args.run_dir / "prepare/complete.json")
        else:
            run_stage(args)
    except (OSError, ValueError, KeyError, sqlite3.Error, subprocess.CalledProcessError) as error:
        cli.exit(2, f"Validation failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
