"""Inventory a rendered KOVAR map and prepare its reviewed housekeeping AF3 pairs."""
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from ko_variation.discovery_store import digest, write_gzip

from .saureus_validation_af3 import finalize_bundle, job_json, positive_seed_list, reviewed_housekeeping
from .saureus_validation_pool import (
    TYPING_COUNT_FIELDS, Patterns, first_file, fully_coding, pair_id, pair_key, prepare_inputs, protein_hash,
    read_locus_annotations, save_json, table, type_loci, unique, write_table,
)


SUPPORT_FIELDS = ("gene_a", "gene_b", "u", "v", "u_gene", "v_gene")
PAIR_FIELDS = ("pair_id", "gene_a", "gene_b")
WITNESS_QC_FIELDS = ("coding_allele_witnesses", "carriage_witnesses", "intergenic_witnesses",
                     "unresolved_witnesses", "protein_witnesses_checked", "no_joint_protein_witnesses")
AUDIT_FIELDS = (*PAIR_FIELDS, "saved_witnesses", *WITNESS_QC_FIELDS, "joint_isolates",
                "joint_protein_pairs", "selected_isolates", "tied_protein_pairs", "status", "selection_mode")
EDGE_JOB_FIELDS = (*PAIR_FIELDS, "job_name", "chain_a", "chain_b", "protein_sha256_a", "protein_sha256_b",
                   "joint_isolates", "joint_protein_pairs", "selected_isolates", "tied_protein_pairs",
                   "selection_mode")
JOB_FIELDS = ("job_name", "input_json", "protein_sha256_a", "protein_sha256_b", "linked_edges")


def inventory_sources(args, *, coverage=False):
    args.map_html = args.map_html or first_file([args.map_dir / "map.html", args.map_dir / "map_saureus.html"])
    args.map_support = args.map_dir / "gene_pair_support.tsv.gz"
    paths = [args.map_html, args.map_support]
    if args.housekeeping:
        if not reviewed_housekeeping(args.housekeeping):
            raise ValueError(f"No reviewed genes in {args.housekeeping}. The templates command only creates a header.")
        paths.append(args.housekeeping)
    if args.housekeeping or coverage:
        args.annotation = args.annotation or args.map_dir / "annotation/locus_to_gene.tsv"
        args.work, args.fasta, args.unitigs, args.panaroo, args.gene_data = prepare_inputs(args)
        paths.extend((args.annotation, args.fasta, args.unitigs, args.panaroo, args.gene_data,
                      args.results / "run_identity.json", args.results / "unitigs.tsv.gz",
                      args.work / "prepared.json", args.work / "patterns.bin"))
    return paths


def rendered_edges(path):
    content = path.read_text(encoding="utf-8-sig")
    match = re.search(r'<script id="data" type="application/json">(.*?)</script>', content, re.DOTALL)
    if match is None:
        raise ValueError(f"Missing KOVAR graph data in {path}")
    document = json.loads(match[1])
    nodes = unique(document["nodes"], "gene")
    named = {gene for gene, node in nodes.items() if node.get("annotation_names", "").strip()}
    edges = {}
    seen = set()
    for row in document["edges"]:
        genes = pair_key(row["gene_a"], row["gene_b"])
        if genes in seen or genes[0] == genes[1] or not set(genes) <= nodes.keys():
            raise ValueError(f"Duplicate, self, or unknown map edge {genes}")
        seen.add(genes)
        if set(genes) <= named:
            edges[genes] = int(row["n_locus_pairs"])
    return edges, dict(map_nodes=len(nodes), named_nodes=len(named), map_edges=len(seen), named_edges=len(edges))


def supporting_unitigs(path, edges):
    groups = {genes: set() for genes in edges}
    for row in table(path, SUPPORT_FIELDS):
        genes = (row["gene_a"], row["gene_b"])
        if genes not in groups:
            continue
        u, v = int(row["u"]), int(row["v"])
        if not 0 <= u < v or pair_key(row["u_gene"], row["v_gene"]) != genes:
            raise ValueError(f"Invalid support orientation for {genes}/{u}/{v}")
        witness = (u, v) if row["u_gene"] == genes[0] else (v, u)
        if witness in groups[genes]:
            raise ValueError(f"Duplicate support for {genes}/{u}/{v}")
        groups[genes].add(witness)
    for genes, group in groups.items():
        if not group or edges[genes] != len(group):
            raise ValueError(f"Map HTML and support disagree for {genes}: expected {edges[genes]}, found {len(group)}")
    return groups


def expected_unitig_genes(groups):
    expected = defaultdict(set)
    for genes, witnesses in groups.items():
        for pair in witnesses:
            for unitig, gene in zip(pair, genes):
                expected[unitig].add(gene)
    return expected


def load_map_proteins(args, expected, *, diagnostics=None):
    patterns = Patterns(args.work, args.results)
    wanted = set(expected)
    if any(u >= len(patterns.pids) or patterns.pids[u] < 0 for u in wanted):
        raise ValueError("Map unitig IDs are incompatible with the discovery checkpoint")
    map_annotations = read_locus_annotations(args.annotation, wanted)
    annotations = {u: row for u, row in map_annotations.items() if row["gene"] in expected[u]}
    try:
        loci, isoforms = type_loci(wanted, annotations, patterns, args.unitigs, args.panaroo,
                                 args.gene_data, {}, {}, {}, diagnostics=diagnostics)
    finally:
        patterns.present.cache_clear()
    return loci, isoforms, map_annotations


def reviewed_edges(groups, housekeeping):
    allowed = reviewed_housekeeping(housekeeping) if housekeeping else {}
    return {genes: group for genes, group in groups.items() if set(genes) <= allowed.keys()
            and allowed[genes[0]]["compartment"] == allowed[genes[1]]["compartment"]}


def joint_states(genes, witnesses, loci, isoforms, *, gene_pair=False):
    proteins_by_isolate, counts = {}, Counter()
    for u, v in witnesses:
        left, right = loci[u], loci[v]
        classes = {left["unitig_class"], right["unitig_class"]}
        intergenic = classes & {"intergenic", "intergenic_proximity"}
        if (left["gene"], right["gene"]) != genes:
            counts["unresolved_witnesses"] += 1
            continue
        if "unresolved" in classes:
            counts["unresolved_witnesses"] += 1
        elif intergenic:
            counts["intergenic_witnesses"] += 1
        elif "gene_carriage" in classes:
            counts["carriage_witnesses"] += 1
        else:
            counts["coding_allele_witnesses"] += 1
        if intergenic:
            continue
        a, b = isoforms.get(u, {}), isoforms.get(v, {})
        if classes != {"coding_allele"} and not (gene_pair and a and b):
            continue
        counts["protein_witnesses_checked"] += 1
        joint = {sample: (a[sample][1], b[sample][1])
                 for sample in a.keys() & b.keys() if a[sample][2] != b[sample][2]}
        if not joint:
            counts["no_joint_protein_witnesses"] += 1
        for sample, sequence_pair in joint.items():
            if proteins_by_isolate.setdefault(sample, sequence_pair) != sequence_pair:
                raise ValueError(f"Conflicting complete protein sequences at {genes} in isolate {sample}")
    return Counter(proteins_by_isolate.values()), counts


def most_frequent_pair(states):
    count = max(states.values())
    tied = [pair for pair, n in states.items() if n == count]
    pair = min(tied, key=lambda items: tuple(map(protein_hash, items)))
    return pair, count, len(tied)


def audit_af3_coverage(args, stage):
    """Count technical coverage across the named map with aggregate output."""
    edges, summary = rendered_edges(args.map_html)
    if not edges:
        raise ValueError("The map contains no edges with two named genes")
    groups = supporting_unitigs(args.map_support, edges)
    expected = expected_unitig_genes(groups)
    print(f"Checking {len(expected):,} distinct unitigs across {len(groups):,} named edges", flush=True)
    loci, isoforms, _ = load_map_proteins(args, expected)
    reviewed = reviewed_edges(groups, args.housekeeping)
    counts = dict.fromkeys(("with_joint_proteins", "below_min_shared_isolates", "eligible_edges"), 0)
    reviewed_counts = counts.copy()
    technical_jobs, reviewed_jobs = set(), set()
    for genes, witnesses in groups.items():
        states, _ = joint_states(genes, witnesses, loci, isoforms, gene_pair=True)
        if not states:
            continue
        counts["with_joint_proteins"] += 1
        in_panel = genes in reviewed
        if in_panel:
            reviewed_counts["with_joint_proteins"] += 1
        pair, count, _ = most_frequent_pair(states)
        if count < args.min_shared_isolates:
            counts["below_min_shared_isolates"] += 1
            if in_panel:
                reviewed_counts["below_min_shared_isolates"] += 1
            continue
        hashes = pair_key(*(protein_hash(sequence) for sequence in pair))
        counts["eligible_edges"] += 1
        technical_jobs.add(hashes)
        if in_panel:
            reviewed_counts["eligible_edges"] += 1
            reviewed_jobs.add(hashes)
    summary.update(
        support_rows=sum(edges.values()), min_shared_isolates=args.min_shared_isolates,
        unitigs=dict(total=len(loci), with_assigned_gene=sum(bool(row["gene"]) for row in loci.values()),
                     with_fully_coding_hits=sum(bool(row["hits"]) and fully_coding(row["hits"])
                                                for row in loci.values()),
                     with_verified_full_length_protein=len(isoforms),
                     by_class=dict(Counter(row["unitig_class"] for row in loci.values())),
                     protein_verified_by_class=dict(Counter(loci[u]["unitig_class"] for u in isoforms))),
        map_gene_pair_coverage=dict(**counts, unique_inputs=len(technical_jobs),
                                    without_joint_proteins=len(groups) - counts["with_joint_proteins"]),
        reviewed_export_coverage=dict(panel_supplied=bool(args.housekeeping), panel_edges=len(reviewed),
                                      **reviewed_counts, unique_inputs=len(reviewed_jobs),
                                      without_joint_proteins=len(reviewed) - reviewed_counts["with_joint_proteins"]),
    )
    save_json(stage / "coverage_summary.json", summary)
    print(json.dumps(summary, indent=2))


def prepare_af3_map(args, stage, sources):
    edges, summary = rendered_edges(args.map_html)
    if not edges:
        raise ValueError("The map contains no edges with two named genes")
    groups = supporting_unitigs(args.map_support, edges)
    write_gzip(stage / "map_unitig_pairs.tsv.gz", (*PAIR_FIELDS, "unitig_a", "unitig_b"),
               ((pair_id(genes), *genes, *witness) for genes, witnesses in sorted(groups.items())
                for witness in sorted(witnesses)))
    summary.update(named_support_rows=sum(edges.values()),
                   named_unitigs=len({u for witnesses in groups.values() for pair in witnesses for u in pair}))
    eligible = reviewed_edges(groups, args.housekeeping)
    summary["reviewed_same_compartment_edges"] = len(eligible)
    loci, isoforms, details = {}, {}, {}
    if eligible:
        expected_genes = expected_unitig_genes(eligible)
        loci, isoforms, map_annotations = load_map_proteins(args, expected_genes, diagnostics=details)
        for unitig, row in details.items():
            observed = map_annotations.get(unitig, {}).get("gene", "")
            expected = expected_genes[unitig]
            row.update(expected_genes="|".join(sorted(expected)), annotation_gene=observed,
                       complete_carrier_proteins=len(isoforms.get(unitig, {})))
            if observed and expected != {observed}:
                mismatch = "map_gene_mismatch"
                row["reason"] = (f"{mismatch}|{row['reason']}" if row["unitig_class"] == "unresolved"
                                 and row["reason"] != "no_resolved_mapping" else mismatch)
    write_table(stage / "unitig_typing.tsv",
                ("unitig", "gene", "unitig_class", "complete_carrier_proteins", "expected_genes",
                 "annotation_gene", "reason", *TYPING_COUNT_FIELDS),
                (row for _, row in sorted(details.items())))
    reason_counts = Counter(reason for row in details.values() for reason in row["reason"].split("|")
                            if row["unitig_class"] == "unresolved" or reason == "map_gene_mismatch")
    selection_mode = "gene_pair" if args.gene_pair else "resolved_coding_alleles"
    missing_witness = "no_verified_protein_witness" if args.gene_pair else "no_resolved_coding_allele_pair"
    records, edge_jobs, jobs = [], [], {}
    for genes, witnesses in sorted(groups.items()):
        record = dict(zip(PAIR_FIELDS, (pair_id(genes), *genes)), saved_witnesses=len(witnesses),
                      status="outside_reviewed_housekeeping_panel", selection_mode=selection_mode)
        if genes in eligible:
            states, counts = joint_states(genes, witnesses, loci, isoforms, gene_pair=args.gene_pair)
            record.update({key: counts[key] for key in WITNESS_QC_FIELDS})
            record.update(joint_isolates=sum(states.values()), joint_protein_pairs=len(states))
            record["status"] = ("no_joint_full_length_proteins" if counts["protein_witnesses_checked"]
                                else missing_witness)
            if states:
                pair, selected_isolates, tied = most_frequent_pair(states)
                record.update(selected_isolates=selected_isolates, tied_protein_pairs=tied,
                              status="below_min_shared_isolates")
                if selected_isolates >= args.min_shared_isolates:
                    hashes = tuple(map(protein_hash, pair))
                    chain_a, chain_b = ("A", "B") if hashes[0] <= hashes[1] else ("B", "A")
                    job_hashes = pair_key(*hashes)
                    job_name = "complex_" + "_".join(h[:16] for h in job_hashes)
                    job = (job_hashes, pair if chain_a == "A" else pair[::-1])
                    if jobs.setdefault(job_name, job) != job:
                        raise ValueError(f"Clashing AF3 input identity: {job_name}")
                    record["status"] = "prepared"
                    edge_jobs.append(record | dict(job_name=job_name, chain_a=chain_a, chain_b=chain_b,
                                                   protein_sha256_a=hashes[0], protein_sha256_b=hashes[1]))
        records.append(record)
    write_table(stage / "edge_qc.tsv", AUDIT_FIELDS, records)
    write_table(stage / "edge_to_job.tsv", EDGE_JOB_FIELDS,
                ({key: r[key] for key in EDGE_JOB_FIELDS} for r in edge_jobs))
    job_counts = Counter(row["job_name"] for row in edge_jobs)
    job_rows = [dict(job_name=name, input_json=f"inputs/{name}.json", protein_sha256_a=hashes[0],
                     protein_sha256_b=hashes[1], linked_edges=job_counts[name])
                for name, (hashes, _) in sorted(jobs.items())]
    write_table(stage / "af3_jobs.tsv", JOB_FIELDS, job_rows)
    summary.update(selection_mode=selection_mode, edge_status_counts=dict(Counter(r["status"] for r in records)),
                   unitig_typing_reason_counts=dict(reason_counts.most_common()),
                   min_shared_isolates=args.min_shared_isolates, prepared_edges=len(edge_jobs), jobs=len(jobs),
                   input_sha256={str(path): digest(path) for path in sources})
    save_json(stage / "map_af3_summary.json", summary)
    print(f"{len(groups)} named edges, {len(edge_jobs)} prepared edges, {len(jobs)} unique AF3 inputs"
          f" ({selection_mode})")
    if reason_counts:
        print("Unitig typing failures (each reason counts affected unitigs): "
              + ", ".join(f"{reason}={count}" for reason, count in reason_counts.most_common()))
    if not jobs:
        filename = args.run_dir.name + ".af3-input.tar.gz"
        for name in (filename, filename + ".sha256"):
            (stage / name).unlink(missing_ok=True)
        return None
    seeds = positive_seed_list(args.seeds)
    with TemporaryDirectory(dir=stage) as temp:
        bundle = Path(temp)
        (bundle / "inputs").mkdir()
        for name, (_, pair) in sorted(jobs.items()):
            save_json(bundle / "inputs" / f"{name}.json", job_json(name, *pair, seeds))
        write_table(bundle / "af3_jobs.tsv", JOB_FIELDS, job_rows)
        write_table(bundle / "edge_to_job.tsv", EDGE_JOB_FIELDS,
                    ({key: row[key] for key in EDGE_JOB_FIELDS} for row in edge_jobs))
        save_json(bundle / "manifest.json", dict(schema_version=1, run_id=args.run_dir.name, jobs=len(jobs),
                  edges=len(edge_jobs), model_seeds=seeds, dialect="alphafold3", input_version=1,
                  selection_mode=selection_mode))
        archive = finalize_bundle(stage, bundle, args.run_dir.name)
    return archive
