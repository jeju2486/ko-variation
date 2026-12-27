"""Prepare an evidence-blind S. aureus case/control panel from KOVAR outputs."""
from collections import Counter, defaultdict
from contextlib import closing
from functools import lru_cache
import csv
import gzip
import json
from hashlib import sha256
import math
from pathlib import Path
import random
import re
import shutil
import sqlite3
import subprocess
import sys
from types import SimpleNamespace

import numpy as np

from kovar_research import annotation_inputs
from ko_variation import discovery_nulls
from kovar_research.checkpoint import cache_matches, stage_identity
from ko_variation.discovery_store import digest, get_meta, localize_graph_paths, open_patterns
from ko_variation.glmm import KinshipEigensystem, fit_null_glmm, score_predictor
from threadpoolctl import threadpool_limits


TYPED_UNITIG_CLASSES = {"gene_carriage", "coding_allele", "intergenic"}
DNA_COMPLEMENT = str.maketrans("ACGT", "TGCA")
TYPING_COUNT_FIELDS = ("unitig_carriers", "cluster_carriers", "present_without_cluster",
                       "present_without_exact_cds", "exact_cds_without_unitig", "missing_cds",
                       "multicopy", "unitig_present_missing_or_multicopy")


def table(path, required=(), delimiter="\t"):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} lacks columns {', '.join(sorted(missing))}")
        yield from reader


def write_table(path, fields, rows, *, preserve_identical=False):
    temporary = path.with_name(path.name + ".partial")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if (preserve_identical and path.is_file() and path.stat().st_size == temporary.stat().st_size
            and digest(path) == digest(temporary)):
        temporary.unlink()
    else:
        temporary.replace(path)


def save_json(path, value):
    temporary = path.with_name(path.name + ".partial")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def unique(rows, key):
    result = {}
    for row in rows:
        value = row[key]
        if not value or value in result:
            raise ValueError(f"Missing or duplicate {key}: {value!r}")
        result[value] = row
    return result


def first_file(paths):
    for path in paths:
        if path.is_file():
            return path
    raise ValueError("Missing required file; checked " + ", ".join(map(str, paths)))


def pair_key(a, b):
    return tuple(sorted((a, b)))


def pair_id(genes):
    return "pair_" + sha256(json.dumps(genes).encode()).hexdigest()[:24]


def gene_symbols(value):
    return {term for part in re.split(r"[;,|]+|~~~", value) if (term := part.strip().casefold())
            and re.fullmatch(r"[a-z][a-z0-9_.-]*", term)
            and not re.fullmatch(r"group_\d+|hypothetical|unknown|unnamed", term)}


def protein_hash(sequence):
    return sha256(sequence.upper().removesuffix("*").encode()).hexdigest()


def panaroo_gene_symbols(path):
    clusters = unique(table(path, ("Gene",), delimiter=","), "Gene")
    return {gene: gene_symbols(row.get("Non-unique Gene name", "") or gene) for gene, row in clusters.items()}


def p_upper(row):
    return float(row.get("p_upper") or row["p_exact"])


def map_support(path, associations, cutoff, alpha, *, scanner_cutoff=None):
    support = {}
    for row in table(path, ("u", "v", "u_gene", "v_gene", "gene_a", "gene_b",
                            "p_upper", "min_distance")):
        key = (int(row["u"]), int(row["v"]))
        if (key in support or not 0 <= key[0] < key[1]
                or not row["gene_a"] or not row["gene_a"] < row["gene_b"]
                or pair_key(row["u_gene"], row["v_gene"]) != (row["gene_a"], row["gene_b"])):
            raise ValueError(f"Duplicate or inconsistent map support: {key}")
        support[key] = row
    discovered, distal, validated = set(), set(), {}
    for row in table(associations, ("u", "v", "distance_status", "min_distance",
                                    "connected_genomes", "p_upper", "p_exact")):
        key = pair_key(int(row["u"]), int(row["v"]))
        discovered.add(key)
        distance = float(row["min_distance"] or "nan")
        classification_cutoff = cutoff if scanner_cutoff is None else scanner_cutoff
        if row["distance_status"] == "LOCAL" and distance > classification_cutoff:
            raise ValueError(f"Exported LOCAL distance {distance:g} bp exceeds the proposed "
                             f"{classification_cutoff} bp cutoff. Supply the discovery run's recorded --distal-bp.")
        if scanner_cutoff is not None and row["distance_status"] == "DISTAL" and distance <= scanner_cutoff:
            raise ValueError(f"Exported DISTAL distance {distance:g} bp conflicts with the discovery cutoff "
                             f"{scanner_cutoff} bp.")
        if row["distance_status"] == "DISTAL" and distance > cutoff and p_upper(row) <= alpha:
            distal.add(key)
        if key not in support:
            continue
        source = support[key]
        probability = p_upper(row)
        if (row["distance_status"] != "DISTAL" or not distance > cutoff
                or int(row["connected_genomes"]) <= 0 or not 0 <= probability <= alpha
                or not math.isclose(distance, float(source["min_distance"]))
                or not math.isclose(probability, float(source["p_upper"]), rel_tol=1e-8)):
            raise ValueError(f"Functional-map support disagrees with discovery pair {key}")
        validated[key] = source | {"distance": distance, "connected": int(row["connected_genomes"]),
                                   "probability": probability,
                                   "predictor_pattern": row.get("predictor_pattern", ""),
                                   "response_pattern": row.get("response_pattern", "")}
    if missing := support.keys() - validated.keys():
        raise ValueError(f"{len(missing)} map pairs missing from discovery, including {min(missing)}")
    if not validated:
        raise ValueError("No certified distal support in functional map")
    return validated, discovered, distal


class Patterns:
    def __init__(self, work, results):
        self.work = work
        self.info = json.loads((work / "prepared.json").read_text(encoding="utf-8"))
        self.packed = open_patterns(work, self.info)
        self.n = self.info["n"]
        self.samples = self.info["samples"]
        self.sample_index = {name: i for i, name in enumerate(self.samples)}
        self.pids = np.full(self.info["loci"], -1, dtype=np.int32)
        self.counts = np.full(self.info["loci"], -1, dtype=np.int32)
        seen = np.zeros(self.info["loci"], dtype=bool)
        for row in table(results / "unitigs.tsv.gz", ("unitig_id", "pattern_id", "present", "n_samples")):
            i = int(row["unitig_id"])
            if not 0 <= i < len(seen) or seen[i] or int(row["n_samples"]) != self.n:
                raise ValueError(f"Unitig universe differs from checkpoint at {i}")
            seen[i] = True
            if row["pattern_id"]:
                self.pids[i] = int(row["pattern_id"])
                self.counts[i] = int(row["present"])
                if not 0 <= self.pids[i] < len(self.packed) or not 0 < self.counts[i] < self.n:
                    raise ValueError(f"Invalid eligible pattern for unitig {i}")
        if not seen.all():
            raise ValueError("Unitig export is incomplete")
        self.popcount = np.array([i.bit_count() for i in range(256)], dtype=np.uint8)

    @lru_cache(maxsize=8192)
    def present(self, unitig):
        return np.unpackbits(self.packed[self.pids[unitig]], bitorder="little", count=self.n).astype(bool)

    def eligible(self, a, b, minimum):
        if self.pids[a] == self.pids[b]:
            return False
        both = int(self.popcount[self.packed[self.pids[a]] & self.packed[self.pids[b]]].sum())
        na, nb = map(int, self.counts[[a, b]])
        return min(both, na-both, nb-both, self.n-na-nb+both) >= minimum

    @lru_cache(maxsize=1)
    def covariance(self):
        return np.load(self.work / "K.npy", mmap_mode="r")

    @lru_cache(maxsize=8192)
    def spread(self, unitig):
        # Mean relatedness within carrier and noncarrier groups, relative to
        # between-group relatedness. High values indicate lineage concentration.
        contrast = self.present(unitig).astype(float)
        contrast -= contrast.mean()
        contrast /= np.abs(contrast).sum() / 2
        return float(contrast @ self.covariance() @ contrast)

    def verify_checkpoint_catalogue(self, database):
        catalogue = database.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='unitigs'").fetchone()
        if not catalogue:
            raise ValueError("Discovery work.sqlite lacks its unitig catalogue; check --work")
        seen = 0
        for unitig, pattern, present in database.execute("SELECT id,pattern,present FROM unitigs ORDER BY id"):
            if (unitig != seen or unitig >= len(self.pids)
                    or self.pids[unitig] != (-1 if pattern is None else pattern)
                    or (pattern is not None and self.counts[unitig] != present)):
                raise ValueError(f"Discovery work.sqlite and unitigs.tsv.gz disagree at unitig {unitig}; check --work")
            seen += 1
        if seen != len(self.pids):
            raise ValueError("Discovery work.sqlite and unitigs.tsv.gz have different unitig counts; check --work")

    def null_backend(self, results):
        identity = json.loads((results / "run_identity.json").read_text(encoding="utf-8"))
        return identity.get("settings", {}).get("null_backend", "dense")


class ControlCacheCorruption(ValueError):
    """An optional SQLite cache could not be read because its image is corrupt."""


def control_cache_query(database, table, sql, params=()):
    try:
        return database.execute(sql, params).fetchall()
    except sqlite3.DatabaseError as error:
        code = getattr(error, "sqlite_errorcode", 0) & 0xff
        corrupt = (getattr(sqlite3, "SQLITE_CORRUPT", 11), getattr(sqlite3, "SQLITE_NOTADB", 26))
        if code in corrupt or str(error) in {"database disk image is malformed", "file is not a database"}:
            raise ControlCacheCorruption(f"{table}: {error}") from error
        raise


class ControlScores:
    """Read certified decisions and use KOVAR's own score test for new pairs."""

    def __init__(self, patterns, database, results, alpha):
        self.patterns = patterns
        self.database = database
        self.alpha = alpha
        self.backend = patterns.null_backend(results)
        if database is None:
            required = {"patterns.bin", "K.npy", "K_values.npy", "K_vectors.npy"}
            if self.backend == "tree":
                required.add("tree.npz")
            if missing := required - patterns.info.get("products", {}).keys():
                raise ValueError("Cannot recover validation scoring without discovery array checksums for "
                                 + ", ".join(sorted(missing)))
            self.has_compact = self.has_external_nulls = False
            self.aliases = None
        else:
            tables = {name for (name,) in control_cache_query(
                database, "sqlite_master", "SELECT name FROM sqlite_master WHERE type='table'")}
            self.has_compact = "compact_rejections" in tables
            self.has_external_nulls = "external_nulls" in tables
            self.aliases = discovery_nulls.open_aliases(patterns.work)

    @lru_cache(maxsize=1)
    def solver(self):
        work = self.patterns.work
        eigen = KinshipEigensystem(np.load(work / "K_values.npy", mmap_mode="r"),
                                  np.load(work / "K_vectors.npy", mmap_mode="r"),
                                  self.patterns.info["shared_covariance"])
        if self.backend == "dense":
            return {"kinship_eigensystem": eigen}
        if self.backend != "tree":
            raise ValueError(f"Unsupported discovery null backend {self.backend}")
        from ko_variation.tree_null import TreeAlgebra
        with np.load(work / "tree.npz", allow_pickle=False) as arrays:
            tree = TreeAlgebra(*(arrays[k] for k in ("left", "right", "tip", "length")))
        return {"kinship_eigensystem": eigen, "tree_algebra": tree}

    def bits(self, pattern):
        return np.unpackbits(self.patterns.packed[pattern], bitorder="little", count=self.patterns.n)

    @staticmethod
    @lru_cache(maxsize=8192)
    def verify_null(path, expected):
        if digest(path) != expected:
            raise ValueError(f"Null model cache checksum differs: {path}")

    @lru_cache(maxsize=8)
    def fitted_null(self, response):
        work = self.patterns.work
        folder = work / "null_models" / f"{response//1000:06d}"
        manifest = folder / f"null_{response:09d}.json"
        if not manifest.is_file() and self.has_external_nulls:
            external = control_cache_query(self.database, "external_nulls",
                                           "SELECT path FROM external_nulls WHERE pid=?", (response,))
            if external and Path(external[0][0]).is_file():
                manifest = Path(external[0][0])
        solver = self.solver()
        y = self.bits(response)
        if manifest.is_file():
            record = json.loads(manifest.read_text(encoding="utf-8"))
            if record.get("format") == 2 and record.get("pattern") == response:
                if record["status"] != "OK":
                    return None
                eigen = solver["kinship_eigensystem"]
                cache = discovery_nulls.load(record, manifest, eigen, self.verify_null,
                                             solver.get("tree_algebra"))
                if not np.array_equal(y, cache["y"]):
                    raise ValueError(f"Cached null response differs for pattern {response}")
                discovery_nulls.complete(cache, self.patterns.covariance(), eigen)
                return cache
        fit, cache = fit_null_glmm(response, y.astype(float), self.patterns.covariance(), **solver)
        return cache if fit.status == "OK" else None

    def null(self, response):
        canonical = int(self.aliases[response]) if self.aliases is not None else response
        cache = self.fitted_null(canonical)
        if cache is None and canonical != response:
            return self.fitted_null(response)
        if cache is None or canonical == response:
            return cache
        y = self.bits(response)
        if not np.array_equal(y, 1-cache["y"]):
            raise ValueError(f"Invalid response complement alias for pattern {response}")
        return dict(cache, y=y.astype(float), mu=1-cache["mu"])

    @lru_cache(maxsize=65536)
    def certify(self, a, b):
        u, v = pair_key(int(self.patterns.pids[a]), int(self.patterns.pids[b]))
        if self.database is not None:
            saved = control_cache_query(self.database, "decisions", "SELECT final FROM decisions WHERE u=? AND v=?",
                                        (u, v))
            if not saved and self.has_compact:
                saved = control_cache_query(self.database, "compact_rejections",
                                            "SELECT final FROM compact_rejections WHERE u=? AND v=?", (u, v))
            if saved and saved[0][0] in (-2, -1, 1):
                return saved[0][0] == -1, "saved_decision", ""
        cache = self.null(v)
        if cache is None:
            return False, "failed_null", ""
        predictor = self.bits(u)
        score = score_predictor(predictor.astype(float), cache, compute_spa_adjustment=False)
        p = score.p_score
        source = "exact_score" if self.database is None and score.status == "OK" else score.status
        return score.status == "OK" and math.isfinite(p) and p > self.alpha, source, p


def proposals(case_keys, patterns, discovered, minimum, rng, draws, frequency):
    ordered = np.argsort(patterns.counts, kind="stable")
    counts = patterns.counts[ordered]
    by_case = {}
    for key in case_keys:
        pairs = set()
        for anchor, counterpart in (key, key[::-1]):
            count = patterns.counts[counterpart]
            width = frequency * patterns.n
            start = counts.searchsorted(max(1, count-width))
            end = counts.searchsorted(count+width, side="right")
            if end == start:
                continue
            drawn = 0
            for offset in rng.sample(range(start, end), min(end-start, draws * 6)):
                other = int(ordered[offset])
                candidate = pair_key(anchor, other)
                if candidate in discovered or not patterns.eligible(anchor, other, minimum):
                    continue
                pairs.add(candidate)
                drawn += 1
                if drawn >= draws:
                    break
        by_case[key] = sorted(pairs)
    return by_case


def annotation_reference(args, stage, panaroo):
    from kovar_research.functional_map import recover_inputs
    bakta = args.bakta
    if args.gff_dir is None and bakta is None:
        bakta = next((path for path in (
            args.root / "panaroo_saureus_output/bakta",
            args.map_dir / "recovered_annotations") if path.is_dir()), None)
    if bakta is None:
        gff = args.gff_dir or args.root / "panaroo_saureus_output/panaroo_gff"
        if not gff.is_dir():
            raise ValueError("Supply --bakta, --gff-dir, or a shared --annotation TSV")
        bakta = stage / "recovered_annotations"
        recover_inputs(gff, panaroo, bakta)
    return bakta


def existing_annotation_loci(args, source, folder, fasta, unitigs, panaroo, bakta):
    manifest = folder / "annotation.cache.json"
    if not manifest.is_file() or not source.is_file():
        return set()
    mapper = Path(annotation_inputs.__file__).resolve()
    helpers = [mapper, mapper.with_name("locus_annotation.py"), mapper.with_name("pyseer_draft.py")]
    outputs = [folder / name for name in ("locus_to_gene.tsv", "annotation_status.tsv",
                 "gene_catalog.tsv", "annotation_summary.json", "contig_boundary_hits.tsv")]
    identity = stage_identity("annotation", [source, fasta, unitigs, panaroo, *helpers],
                              dict(nearby_bp=args.nearby_bp, pyseer_python=args.pyseer_python), [bakta])
    if not cache_matches(manifest, identity, outputs):
        return set()
    return {int(row["locus"]) for row in table(outputs[1], ("locus",))}


def run_mapper(args, stage, wanted, fasta, unitigs, panaroo, bakta, *, controls=False):
    if args.annotation:
        return args.annotation, wanted
    mapping = stage / ("annotation_controls" if controls else "annotation")
    source = stage / ("pairs_to_map_controls.tsv" if controls else "pairs_to_map.tsv")
    cached = existing_annotation_loci(args, source, mapping, fasta, unitigs, panaroo, bakta)
    if wanted <= cached:
        print(f"[validation] reusing {len(cached):,} mapped locus queries from {mapping}", flush=True)
        return mapping / "locus_to_gene.tsv", cached
    prior = getattr(args, "reuse_case_annotation", None)
    if prior and not controls:
        prior_mapping = prior / "annotation"
        cached = existing_annotation_loci(args, prior / "pairs_to_map.tsv", prior_mapping,
                                          fasta, unitigs, panaroo, bakta)
        if wanted <= cached:
            print(f"[validation] reusing {len(cached):,} mapped locus queries from {prior_mapping}", flush=True)
            return prior_mapping / "locus_to_gene.tsv", cached
        print("[validation] prior case annotation cache did not verify; mapping case loci", flush=True)
    write_table(source, ("u", "v"), (dict(u=i, v=i) for i in sorted(wanted)), preserve_identical=True)
    status = annotation_inputs.main(["--selected", str(source), "--fasta", str(fasta), "--unitigs", str(unitigs),
                                     "--panaroo", str(panaroo), "--bakta", str(bakta), "--out", str(mapping),
                                     "--nearby-bp", str(args.nearby_bp), "--pyseer-python", args.pyseer_python,
                                     "--resume"])
    if status:
        raise ValueError(f"Unitig annotation failed with exit {status}; inspect {mapping}")
    return mapping / "locus_to_gene.tsv", wanted


def read_locus_annotations(mapping, wanted):
    result = {}
    for row in table(mapping, ("locus", "gene", "annotation_evidence")):
        locus = int(row["locus"])
        if locus in wanted:
            if locus in result:
                raise ValueError(f"Duplicate annotation for unitig {locus}")
            result[locus] = row
    return result


def type_loci(wanted, annotations, patterns, unitigs, panaroo, gene_data, targets, members, proteins,
              *, diagnostics=None):
    new_genes = {row["gene"] for row in annotations.values()} - members.keys()
    if new_genes:
        additions = panaroo_members(panaroo, set(patterns.samples), new_genes)
        proteins.update(panaroo_sequences(gene_data, additions))
        members.update(additions)
    sequences = read_unitig_sequences(unitigs, set(annotations))
    loci, isoforms = classify(annotations, sequences, patterns, members, proteins, targets)
    for locus in wanted - loci.keys():
        loci[locus] = dict(unitig=locus, gene="", unitig_class="unresolved",
                           label="", product="", target={}, hits=[])
    if diagnostics is not None:
        diagnostics.update((i, typing_detail(i, row, patterns, sequences, members, proteins, {}))
                           for i, row in loci.items())
    return loci, isoforms


def select_allele_cases(support, loci, witness_limit):
    selected, excluded = {}, Counter()
    for genes, keys in support.items():
        ordered = sorted(keys)
        for key in ordered[:witness_limit or None]:
            row = keys[key]
            u, v = (loci[i] for i in key)
            if (u["gene"], v["gene"]) != (row["u_gene"], row["v_gene"]):
                excluded["map_assignment_not_reproduced"] += 1
                continue
            if u["unitig_class"] == v["unitig_class"] == "coding_allele":
                selected[genes] = key
                break
        else:
            excluded["case_without_resolved_witness"] += 1
    return selected, excluded


def read_unitig_sequences(path, wanted):
    result = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            i = int(fields[0])
            if i in wanted:
                dna = fields[1].upper()
                if i in result or not re.fullmatch("[ACGT]+", dna):
                    raise ValueError(f"Invalid or duplicated DNA unitig {i}")
                result[i] = dna
    if set(result) != wanted:
        raise ValueError("Missing original DNA sequences for requested unitigs")
    return result


def panaroo_members(path, samples, wanted):
    result = {}
    seen_samples = set()
    for row in table(path, ("Gene",), delimiter=","):
        seen_samples.update(row.keys() & samples)
        gene = row["Gene"]
        if gene not in wanted:
            continue
        if gene in result:
            raise ValueError(f"Duplicate Panaroo cluster {gene}")
        result[gene] = {}
        for sample in seen_samples:
            members = frozenset(filter(None, re.split(r"[;\t]", (row[sample] or "").strip())))
            if members:
                result[gene][sample] = members
    if missing := samples - seen_samples:
        raise ValueError(f"{len(missing)} retained samples are absent from Panaroo, e.g. {min(missing)}")
    return result


def panaroo_sequences(path, members):
    wanted = defaultdict(set)
    for carriers in members.values():
        for sample, features in carriers.items():
            if len(features) == 1:
                wanted[sample].update(features)
    result = {}
    fields = ("gff_file", "clustering_id", "annotation_id", "prot_sequence", "dna_sequence")
    if not wanted:
        return result
    for row in table(path, fields, delimiter=","):
        sample = row["gff_file"]
        for feature in {row["clustering_id"], row["annotation_id"]} & wanted.get(sample, set()):
            key = (sample, feature)
            dna = sys.intern(row["dna_sequence"].upper())
            protein = sys.intern(row["prot_sequence"].upper().removesuffix("*"))
            content = (dna, protein, row["annotation_id"])
            if key in result and result[key] != content:
                raise ValueError(f"Conflicting Panaroo sequences for {sample}/{feature}")
            result[key] = content
    return result


def match_sites(hits, target):
    if not target or not all(target.get(k) for k in ("reference", "contig", "citation")):
        return False
    pos = int(target["variant_position"])
    return any(hit["reference"] == target["reference"] and hit["annotation_contig"] == target["contig"]
               and int(hit["hit_start"]) <= pos <= int(hit["hit_end"]) for hit in hits)


@lru_cache(maxsize=8192)
def complete_protein(cds, protein):
    from Bio.Data.CodonTable import TranslationError
    from Bio.Seq import Seq
    if not re.fullmatch("[ACGT]+", cds) or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", protein):
        return False
    try:
        return str(Seq(cds).translate(table=11, cds=True)) == protein
    except TranslationError:
        return False


def fully_coding(hits):
    return all(hit["annotation_class"] == "coding" and hit["gene_start"] <= hit["hit_start"]
               and hit["hit_end"] <= hit["gene_end"] for hit in hits)


def observed_cds_states(dna, carriers, proteins):
    rc = dna.translate(DNA_COMPLEMENT)[::-1]
    exact, missing, multicopy = {}, set(), set()
    for sample, features in carriers.items():
        if len(features) != 1:
            multicopy.add(sample)
            continue
        data = proteins.get((sample, next(iter(features))))
        if data is None:
            missing.add(sample)
        elif dna in data[0] or rc in data[0]:
            exact[sample] = data
    return exact, missing, multicopy


def classify(annotation, sequences, patterns, members, proteins, targets):
    classifications, isoforms = {}, defaultdict(dict)
    for locus, row in annotation.items():
        gene = row["gene"]
        kind = "unresolved"
        hits = json.loads(row.get("annotation_evidence") or "[]")
        matched_target = {}
        if not hits:
            kind = "unresolved"
        elif all(hit["annotation_class"] in {"upstream", "downstream"} for hit in hits):
            kind = "intergenic_proximity"
            if (target := targets.get(str(locus))) and target["gene"] == gene and match_sites(hits, target):
                kind, matched_target = "intergenic", target
        elif fully_coding(hits) and gene in members:
            carriers = members[gene]
            unitig_carriers = {sample for sample, present in zip(patterns.samples, patterns.present(locus)) if present}
            if unitig_carriers <= carriers.keys():
                exact, missing, multicopy = observed_cds_states(sequences[locus], carriers, proteins)
                unknown = missing | multicopy
                for sample, data in exact.items():
                    coding, protein, _ = data
                    if sample in unitig_carriers and complete_protein(coding, protein):
                        isoforms[locus][sample] = data
                if not unknown and exact.keys() == unitig_carriers:
                    kind = "gene_carriage" if unitig_carriers == carriers.keys() else "coding_allele"
                elif unitig_carriers == carriers.keys() and exact and exact.keys() | unknown == unitig_carriers:
                    # A missing CDS sequence cannot falsify carriage concordance.
                    kind = "gene_carriage"
        classifications[locus] = dict(unitig=locus, gene=gene, unitig_class=kind,
                                      label=row.get("label", ""), product=row.get("product", ""),
                                      target=matched_target, hits=hits)
    return classifications, isoforms


def query_distances(pairs, args, stage, unitigs, graph, provenance_pairs):
    stage.mkdir(parents=True, exist_ok=True)
    paths = args.graph_paths or args.root / "pangwes_saureus_output/saureus/saureus_k61.paths"
    edges = args.edges or unitigs.with_suffix(".edges")
    localized = stage / "graphs.local.paths"
    localize_graph_paths(paths, localized, [("/kovar/", args.root),
                         ("pangwes_saureus_output/", args.root / "pangwes_saureus_output")])
    if graph.get("path_graphs"):
        actual = [Path(line) for line in localized.read_text().splitlines()]
        expected = [checksum for _, checksum in graph["path_graphs"]]
        if len(actual) != len(expected):
            raise ValueError("Local graph path count differs from discovery")
        for path, checksum in zip(actual, expected):
            if digest(path) != checksum:
                raise ValueError(f"Single-genome graph differs from discovery: {path}")
    if graph.get("edges") and (not edges.is_file() or digest(edges) != graph["edges"]):
        raise ValueError("Graph edge file differs from discovery")
    k = int(graph["k"])
    binary = shutil.which(args.unitig_distance)
    if not binary:
        raise ValueError(f"Missing {args.unitig_distance}; activate its environment or pass --unitig-distance")
    help_result = subprocess.run([binary, "--help"], capture_output=True, text=True, check=False)
    help_text = help_result.stdout + help_result.stderr
    pairs = sorted(set(pairs) | provenance_pairs.keys())
    distances = {}
    for start in range(0, len(pairs), 20000):
        batch = pairs[start:start+20000]
        stem = stage / f"graph_distances_{start:07d}"
        query = stem.with_suffix(".queries")
        query.write_text("".join(f"{u} {v} -1 0 0\n" for u, v in batch), encoding="ascii")
        command = [binary, "--unitigs-file", str(unitigs), "--sgg-paths-file", str(localized),
                   "--k-mer-length", str(k), "--queries-file", str(query),
                   "--threads", str(args.threads), "--output-stem", str(stem)]
        if "--edges-file" in help_text:
            if not edges.is_file():
                raise ValueError(f"Missing graph edges {edges}; pass --edges")
            command += ["--edges-file", str(edges)]
        if "--run-sggs-only" in help_text:
            command += ["--run-sggs-only"]
        if "--memory" in help_text:
            command += ["--memory", f"{args.distance_memory_mb}M"]
        with stem.with_suffix(".log").open("w", encoding="utf-8") as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True, cwd=stage)
        outputs = list(stage.glob(stem.name + ".ud*"))
        if len(outputs) != 1:
            raise ValueError(f"Expected one PAN-GWES distance output for {stem}")
        expected = set(batch)
        for line in outputs[0].read_text().splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 9:
                raise ValueError(f"Invalid distance output line: {line}")
            key = pair_key(int(fields[0]), int(fields[1]))
            if key not in expected:
                raise ValueError(f"Unexpected or duplicated graph-distance pair {key}")
            expected.remove(key)
            distances[key] = (float(fields[7]), int(fields[5]))
        if expected:
            raise ValueError(f"{len(expected)} pairs missing from graph distance output")
    for key, row in provenance_pairs.items():
        d, n = distances[key]
        if not math.isclose(d, row["distance"]) or n != row["connected"]:
            raise ValueError(f"Graph replay disagrees with discovery for {key}: {(d, n)}")
    return distances


PAIR_FIELDS = ("pair_id", "gene_a", "gene_b", "unitig_a", "unitig_b", "class_a", "class_b",
               "label_a", "label_b", "frequency_a", "frequency_b", "lineage_a", "lineage_b",
               "gene_frequency_a", "gene_frequency_b", "mapped_opportunities_a", "mapped_opportunities_b",
               "publication_count_a", "publication_count_b", "min_distance", "connected",
               "p_value", "score_source")
REVIEW_FIELDS = ("pair_id", "gene_a", "gene_b", "label_a", "label_b")


def prepare_inputs(args):
    results = args.results
    work = args.work or results / ".kovar_work"
    if not (work / "prepared.json").is_file() and args.work is None:
        summary = json.loads((results / "run_summary.json").read_text(encoding="utf-8"))
        if summary.get("work_directory"):
            work = Path(summary["work_directory"])
    identity = json.loads((results / "run_identity.json").read_text(encoding="utf-8"))
    scanner = identity.get("settings", {}).get("fasta")
    fasta_choices = [results.parent / "prepared_inputs/saureus_k61.sample_ids.fasta",
                     results / "prepared_inputs/saureus_k61.sample_ids.fasta"]
    if scanner:
        fasta_choices.append(Path(scanner))
    fasta = args.fasta or first_file(fasta_choices)
    unitigs = args.unitigs or args.root / "pangwes_saureus_output/saureus/saureus_k61.unitigs"
    panaroo_root = args.root / "panaroo_saureus_output"
    panaroo = args.panaroo or first_file([path / name for path in (panaroo_root / "saureus", panaroo_root)
                for name in ("gene_presence_absence_roary.csv", "gene_presence_absence.csv")])
    gene_data = args.gene_data or first_file([panaroo.parent / "gene_data.csv", panaroo_root / "gene_data.csv"])
    mandatory = (work / "work.sqlite", work / "prepared.json", fasta, unitigs, panaroo, gene_data)
    for path in mandatory:
        if not path.is_file():
            raise ValueError(f"Missing {path}; use the corresponding path override")
    if (expected := identity.get("inputs", {}).get("fasta")) and digest(fasta) != expected:
        raise ValueError(f"Sample-ID FASTA checksum differs from discovery: {fasta}")
    return work, fasta, unitigs, panaroo, gene_data


def original_panaroo(run, override):
    prepared = run / "prepare"
    summary = json.loads((prepared / "prepare_summary.json").read_text(encoding="utf-8"))
    manifest = json.loads((prepared / "complete.json").read_text(encoding="utf-8"))
    original = manifest.get("arguments", {}).get("panaroo")
    if original:
        sources = [row for row in summary["sources"] if Path(row["path"]) == Path(original)]
    else:
        sources = [row for row in summary["sources"] if Path(row["path"]).name in
                   {"gene_presence_absence_roary.csv", "gene_presence_absence.csv"}]
    if len(sources) != 1:
        raise ValueError("Could not identify the Panaroo table recorded by prepare")
    path = override or Path(sources[0]["path"])
    if not path.is_file() or digest(path) != sources[0]["sha256"]:
        raise ValueError(f"Supply the Panaroo table used during prepare, with --panaroo if it moved: {path}")
    return path


def profile_pair(key, loci, patterns, members, opportunities, counts, distance, connected, p, source):
    a, b = sorted(key, key=lambda i: loci[i]["gene"])
    genes = (loci[a]["gene"], loci[b]["gene"])
    row = dict(pair_id=pair_id(genes), gene_a=genes[0], gene_b=genes[1],
               min_distance=distance, connected=connected, p_value=p, score_source=source)
    for unitig, endpoint in zip((a, b), ("a", "b")):
        gene = loci[unitig]["gene"]
        row.update({f"{name}_{endpoint}": value for name, value in
                    dict(unitig=unitig, label=loci[unitig]["label"], **{"class": loci[unitig]["unitig_class"]},
                         frequency=float(patterns.counts[unitig]/patterns.n),
                         lineage=patterns.spread(unitig),
                         gene_frequency=len(members.get(gene, ()))/patterns.n,
                         mapped_opportunities=opportunities[gene],
                         publication_count=counts.get(gene, "")).items()})
    return row


def profile_difference(case, control, args):
    best = math.inf
    for sides in (("a", "b"), ("b", "a")):
        terms = []
        for a, b in zip(("a", "b"), sides):
            if case[f"class_{a}"] != control[f"class_{b}"]:
                break
            distances = (abs(case[f"frequency_{a}"] - control[f"frequency_{b}"]) / args.frequency_caliper,
                         abs(case[f"gene_frequency_{a}"] - control[f"gene_frequency_{b}"]) / args.gene_frequency_caliper,
                         abs(case[f"lineage_{a}"] - control[f"lineage_{b}"]) / args.lineage_caliper,
                         abs(math.log((1 + case[f"mapped_opportunities_{a}"]) /
                                      (1 + control[f"mapped_opportunities_{b}"]))) / math.log(args.opportunity_ratio))
            terms.extend(distances)
            p, q = case[f"publication_count_{a}"], control[f"publication_count_{b}"]
            if p != "" and q != "":
                terms.append(abs(math.log((1+p)/(1+q))) / math.log(args.publication_ratio))
        else:
            if max(terms) <= 1:
                best = min(best, sum(terms))
    return best


def matching_balance(path, matched):
    # Endpoints in gene pairs are exchangeable. Compare ordered minima and
    # maxima rather than alphabetical A/B assignments.
    rows = []
    for field in ("frequency", "gene_frequency", "lineage", "mapped_opportunities", "publication_count"):
        for reducer in (min, max):
            arms = {"case": [], "control": []}
            for row in matched:
                values = [row[f"{field}_{side}"] for side in ("a", "b")]
                if all(value != "" for value in values):
                    arms[row["arm"]].append(reducer(values))
            c, d = arms["case"], arms["control"]
            mean_c, mean_d = (float(np.mean(values)) if values else "" for values in (c, d))
            scale = math.sqrt((np.var(c)+np.var(d))/2) if c and d else 0
            rows.append(dict(metric=f"{field}_{reducer.__name__}", n_case=len(c), n_control=len(d),
                             mean_case=mean_c, mean_control=mean_d,
                             standardized_difference=(mean_c-mean_d)/scale if scale else ""))
    for field in ("min_distance", "connected"):
        c = [r[field] for r in matched if r["arm"] == "case"]
        d = [r[field] for r in matched if r["arm"] == "control"]
        mean_c, mean_d = (float(np.mean(values)) if values else "" for values in (c, d))
        scale = math.sqrt((np.var(c)+np.var(d))/2) if c and d else 0
        rows.append(dict(metric=field, n_case=len(c), n_control=len(d), mean_case=mean_c, mean_control=mean_d,
                         standardized_difference=(mean_c-mean_d)/scale if scale else ""))
    write_table(path, ("metric", "n_case", "n_control", "mean_case", "mean_control",
                       "standardized_difference"), rows)


def distance_settings(database, summary, map_counts, unitigs, args):
    saved = get_meta(database, "distance_identity")
    graph = dict(saved or {})
    sources = {}
    history = summary.get("distance_threshold_history") or []
    discovery_cutoff = graph.get("distal_bp", summary.get("distal_bp"))
    if discovery_cutoff is None and history:
        discovery_cutoff = history[-1]["distal_bp"]
        sources["discovery_cutoff"] = "run_summary distance_threshold_history"
    elif discovery_cutoff is not None:
        sources["discovery_cutoff"] = "checkpoint" if saved else "run_summary"

    if args.distal_bp is not None:
        if discovery_cutoff is not None and int(discovery_cutoff) != args.distal_bp:
            raise ValueError("Supplied --distal-bp disagrees with the discovery cutoff")
        discovery_cutoff = args.distal_bp
        sources.setdefault("discovery_cutoff", "--distal-bp")

    map_cutoff = None
    if map_counts.is_file():
        selection = json.loads(map_counts.read_text(encoding="utf-8"))
        if match := re.search(r"min_distance > (\d+) bp", selection.get("distance_rule", "")):
            map_cutoff = int(match[1])
            sources["map_cutoff"] = "functional map selection_counts.json"
    cutoffs = [int(value) for value in (discovery_cutoff, map_cutoff) if value is not None]
    if not cutoffs:
        raise ValueError("No recorded distal cutoff in the discovery or functional-map metadata. "
                         "Supply the discovery run's recorded --distal-bp.")

    k = graph.get("k", summary.get("kmer_length"))
    if args.kmer_length is not None and k is not None and int(k) != args.kmer_length:
        raise ValueError("Supplied --kmer-length disagrees with the discovery setting")
    if k is not None:
        sources["kmer_length"] = "checkpoint" if "k" in graph else "run_summary"
    elif args.kmer_length is not None:
        k, sources["kmer_length"] = args.kmer_length, "--kmer-length"
    elif match := re.search(r"_k(\d+)(?:[._-]|$)", unitigs.name):
        k, sources["kmer_length"] = int(match[1]), "original unitig filename"
    if k is None or int(k) <= 0:
        raise ValueError("Supply the discovery run's --kmer-length")
    graph["k"] = int(k)
    if graph.get("unitigs") and digest(unitigs) != graph["unitigs"]:
        raise ValueError("Original unitig sequence checksum differs from discovery")
    if min(cutoffs) < 0:
        raise ValueError("Distance metadata contains a negative cutoff")
    scanner_cutoff = int(discovery_cutoff) if discovery_cutoff is not None else None
    return graph, max(cutoffs), sources, scanner_cutoff, bool(saved and graph.get("path_graphs"))


def replay_witnesses(map_rows, count):
    keys = sorted(map_rows, key=lambda key: (map_rows[key]["distance"], key))
    size = min(count, len(keys))
    if size == 1:
        return {keys[0]: map_rows[keys[0]]}
    selected = [keys[i * (len(keys) - 1) // (size - 1)] for i in range(size)]
    return {key: map_rows[key] for key in selected}


def match_prepared_controls(all_cases, candidates, screened, distances, cutoff, patterns, args, scorer):
    used, matched, match_stats, exclusions = set(), [], [], Counter()
    for g, case in all_cases.items():
        eligible = []
        for diff, key, control in candidates[g]:
            distance, connected = distances[key]
            if (not math.isfinite(distance) or distance <= cutoff or connected <= 0
                    or abs(math.log(distance/case["min_distance"])) > math.log(args.distance_ratio)
                    or abs(connected-case["connected"]) > args.connected_caliper*patterns.n):
                continue
            score = diff + abs(math.log(distance/case["min_distance"])) / math.log(args.distance_ratio)
            score += abs(connected-case["connected"]) / (args.connected_caliper*patterns.n)
            eligible.append((score, key, control, distance, connected))
        selected = []
        for _, key, control, distance, connected in sorted(eligible, key=lambda row: row[:2]):
            gid = control["pair_id"]
            if gid in used or gid in {item["pair_id"] for item in selected}:
                continue
            with threadpool_limits(limits=1):
                certified, source, p = scorer.certify(*key)
            if certified:
                selected.append(control | dict(min_distance=distance, connected=connected,
                                               p_value=p, score_source=source))
            else:
                exclusions[f"control_rejected_{source}"] += 1
            if len(selected) >= args.controls:
                break
        match_stats.append(dict(pair_id=case["pair_id"], **screened[g], distal_comparable=len(eligible),
                                controls_found=len(selected), retained=bool(len(selected) == args.controls)))
        if len(selected) != args.controls:
            exclusions["case_without_full_match"] += 1
            continue
        stratum = case["pair_id"]
        matched.append(dict(set_id=stratum, arm="case", **case))
        for control in selected:
            used.add(control["pair_id"])
            matched.append(dict(set_id=stratum, arm="control", **control))
    return matched, match_stats, exclusions


def prepare(args, stage):
    work, fasta, unitigs, panaroo, gene_data = prepare_inputs(args)
    results = args.results
    summary_path = results / "run_summary.json"
    associations = results / "associations.tsv.gz"
    supports = args.map_dir / "gene_pair_support.tsv.gz"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    alpha = float(summary["raw_p_threshold"])
    minimum = int(summary["final_min_cell_count"])
    db_path = (work / "work.sqlite").resolve()
    with closing(sqlite3.connect(db_path.as_uri() + "?mode=ro", uri=True)) as database:
        map_counts = args.map_dir / "selection_counts.json"
        graph, cutoff, distance_sources, scanner_cutoff, has_graph_checksums = distance_settings(
            database, summary, map_counts, unitigs, args)
        map_rows, discoveries, distal_discoveries = map_support(
            supports, associations, cutoff, alpha, scanner_cutoff=scanner_cutoff)
        patterns = Patterns(work, results)
        if summary["samples"] != patterns.n or summary["unique_patterns"] != len(patterns.packed):
            raise ValueError("Discovery summary and checkpoint describe different cohorts")
        for filename, checksum in patterns.info.get("products", {}).items():
            if filename in {"patterns.bin", "K.npy", "K_values.npy", "K_vectors.npy", "tree.npz"}:
                if digest(work / filename) != checksum:
                    raise ValueError(f"Discovery checkpoint product differs from its manifest: {filename}")
        for (a, b), row in map_rows.items():
            if not 0 <= a < b < len(patterns.pids) or not patterns.eligible(a, b, minimum):
                raise ValueError(f"Functional-map pair {(a, b)} lies outside discovery eligibility")
            if row["predictor_pattern"] and row["response_pattern"]:
                key = (int(row["predictor_pattern"]), int(row["response_pattern"]))
                if pair_key(int(patterns.pids[a]), int(patterns.pids[b])) != key:
                    raise ValueError(f"Functional-map pair {(a, b)} disagrees with discovery pattern IDs")
        if not has_graph_checksums:
            patterns.verify_checkpoint_catalogue(database)
        replay = replay_witnesses(map_rows, 5 if has_graph_checksums else 32)
        mode = "checkpoint_graph_checksums_and_replay" if has_graph_checksums else "exported_case_distance_replay"

        # Map and type saved case witnesses before sampling the eligible cases.
        all_gene_cases = defaultdict(dict)
        for key, row in map_rows.items():
            all_gene_cases[(row["gene_a"], row["gene_b"])][key] = row
        case_loci = {locus for key in distal_discoveries for locus in key}
        bakta = annotation_reference(args, stage, panaroo) if not args.annotation else None
        mapping, covered_loci = run_mapper(args, stage, case_loci, fasta, unitigs, panaroo, bakta)
        targets = unique(table(args.regulatory_targets, ("unitig", "gene", "reference", "contig",
                                                        "variant_position", "citation")), "unitig") if args.regulatory_targets else {}
        members, proteins = {}, {}
        annotations = read_locus_annotations(mapping, case_loci)
        loci, isoforms = type_loci(case_loci, annotations, patterns, unitigs, panaroo, gene_data,
                                   targets, members, proteins)
        eligible_cases, exclusions = select_allele_cases(all_gene_cases, loci, args.witnesses_per_case)
        genes = sorted(eligible_cases)
        rng = random.Random(args.seed)
        rng.shuffle(genes)
        if args.case_limit:
            genes = genes[:args.case_limit]
        if not genes:
            raise ValueError("No KOVAR case has a reproducible coding-allele witness at both endpoints")
        case_keys = {g: eligible_cases[g] for g in genes}
        print(f"[validation] {len(eligible_cases):,} allele-resolved KOVAR gene pairs; "
              f"sampling controls for {len(genes):,} cases", flush=True)
        batches = proposals(case_keys.values(), patterns, discoveries, minimum, rng,
                            args.draws_per_endpoint, args.frequency_caliper)
        control_loci = {locus for pairs in batches.values() for pair in pairs for locus in pair} - case_loci
        additional = control_loci - covered_loci
        control_annotations = read_locus_annotations(mapping, control_loci - additional)
        control_mapping = None
        if additional:
            control_mapping, _ = run_mapper(args, stage, additional, fasta, unitigs, panaroo, bakta, controls=True)
            control_annotations.update(read_locus_annotations(control_mapping, additional))
        if control_loci:
            typed, _ = type_loci(control_loci, control_annotations, patterns, unitigs, panaroo, gene_data,
                                  targets, members, proteins)
            loci.update(typed)
        opportunities = Counter(r["gene"] for r in loci.values() if r["unitig_class"] == "coding_allele")
        publications = {}
        if args.gene_context:
            for gene, row in unique(table(args.gene_context, ("gene", "publication_count")), "gene").items():
                if row["publication_count"]:
                    publications[gene] = int(row["publication_count"])
                    if publications[gene] < 0:
                        raise ValueError(f"Negative publication count for {gene}")
        blocked = set(all_gene_cases)
        for u, v in distal_discoveries:
            if loci[u]["gene"] and loci[v]["gene"]:
                blocked.add(pair_key(loci[u]["gene"], loci[v]["gene"]))

        all_cases, candidates, screened = {}, {}, {}
        for g, key in case_keys.items():
            row = map_rows[key]
            case = profile_pair(key, loci, patterns, members, opportunities, publications,
                                row["distance"], row["connected"], row["probability"], "discovery")
            all_cases[g] = case
            possible = []
            allele_resolved = 0
            for candidate in batches[key]:
                a, b = candidate
                ga, gb = loci[a]["gene"], loci[b]["gene"]
                if (not ga or not gb or ga == gb or pair_key(ga, gb) in blocked
                        or loci[a]["unitig_class"] != "coding_allele" or loci[b]["unitig_class"] != "coding_allele"):
                    continue
                allele_resolved += 1
                control = profile_pair(candidate, loci, patterns, members, opportunities,
                                       publications, "", "", "", "")
                diff = profile_difference(case, control, args)
                if math.isfinite(diff):
                    possible.append((diff, candidate, control))
            candidates[g] = possible
            screened[g] = dict(proposed=len(batches[key]), allele_resolved=allele_resolved, comparable=len(possible))
        print(f"[validation] distance verification: {mode}; replaying {len(replay)} exported case pairs", flush=True)
        distances = query_distances((key for rows in candidates.values() for _, key, _ in rows),
                                    args, stage, unitigs, graph, replay)
        print(f"[validation] verified graph distances for {len(distances):,} queries; matching controls", flush=True)
        matching = (all_cases, candidates, screened, distances, cutoff, patterns, args)
        scoring = dict(mode="saved_decisions_with_exact_scoring")
        try:
            scorer = ControlScores(patterns, database, results, alpha)
            matched, match_stats, control_exclusions = match_prepared_controls(*matching, scorer)
        except ControlCacheCorruption as error:
            print(f"[validation] discovery control cache is corrupt ({error}); "
                  "restarting control matching with exact scores from the verified discovery arrays", flush=True)
            scorer = ControlScores(patterns, None, results, alpha)
            matched, match_stats, control_exclusions = match_prepared_controls(*matching, scorer)
            scoring = dict(mode="exact_scores_after_sqlite_corruption", diagnostic=str(error))
        exclusions.update(control_exclusions)

    write_table(stage / "cases.tsv", PAIR_FIELDS, all_cases.values())
    write_table(stage / "matched_sets.tsv", ("set_id", "arm", *PAIR_FIELDS), matched)
    matching_balance(stage / "matching_balance.tsv", matched)
    write_table(stage / "matching_qc.tsv", ("pair_id", "proposed", "allele_resolved", "comparable",
                "distal_comparable", "controls_found", "retained"), match_stats)
    panel = {r["pair_id"]: {x: r[x] for x in REVIEW_FIELDS} for r in [*all_cases.values(), *matched]}
    write_table(stage / "pair_review.tsv", REVIEW_FIELDS, (panel[pid] for pid in sorted(panel)))
    save_json(stage / "unitig_map.json", {i: r for i, r in sorted(loci.items())})
    support_fields = ("pair_id", "u", "v", "u_gene", "v_gene", "u_class", "v_class", "p_upper",
                      "min_distance", "connected")
    write_table(stage / "pair_support.tsv", support_fields,
                (dict(pair_id=pair_id((row["gene_a"], row["gene_b"])), u=u, v=v,
                      u_gene=row["u_gene"], v_gene=row["v_gene"], u_class=loci[u]["unitig_class"],
                      v_class=loci[v]["unitig_class"], p_upper=row["probability"],
                      min_distance=row["distance"], connected=row["connected"])
                 for (u, v), row in sorted(map_rows.items())))
    isoform_fields = ("unitig", "isolate", "feature", "protein", "protein_sha256", "cds_sha256")
    write_table(stage / "same_isolate_proteins.tsv", isoform_fields,
                (dict(unitig=i, isolate=sample, feature=feature, protein=protein,
                      protein_sha256=sha256(protein.encode()).hexdigest(),
                      cds_sha256=sha256(cds.encode()).hexdigest())
                 for i in sorted({int(r[f"unitig_{side}"]) for r in all_cases.values() for side in ("a", "b")})
                 if loci[i]["unitig_class"] in {"gene_carriage", "coding_allele"}
                 for sample, (cds, protein, feature) in sorted(isoforms[i].items())))
    gene_hashes = defaultdict(set)
    with gzip.open(stage / "unitig_sequence_support.tsv.gz", "wt", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("unitig", "isolate", "feature", "unitig_present", "protein_sha256", "cds_sha256"))
        typed = {int(r[f"unitig_{side}"]) for r in [*all_cases.values(), *matched] for side in ("a", "b")}
        for i in sorted(typed):
            gene = loci[i]["gene"]
            present = patterns.present(i)
            for sample, features in sorted(members.get(gene, {}).items()):
                if len(features) != 1 or (data := proteins.get((sample, next(iter(features))))) is None:
                    continue
                cds, protein, feature = data
                protein_hash = sha256(protein.encode()).hexdigest()
                if protein:
                    gene_hashes[gene].add(protein_hash)
                writer.writerow((i, sample, feature, int(present[patterns.sample_index[sample]]),
                                 protein_hash, sha256(cds.encode()).hexdigest()))
    write_table(stage / "gene_protein_hashes.tsv", ("gene", "protein_sha256"),
                (dict(gene=gene, protein_sha256=value) for gene in sorted(gene_hashes)
                 for value in sorted(gene_hashes[gene])))
    sources = (summary_path, associations, results / "unitigs.tsv.gz", results / "run_identity.json",
               supports, fasta, unitigs, panaroo, gene_data, mapping, *(
                   p for p in (args.regulatory_targets, args.gene_context, map_counts, control_mapping) if p and p.is_file()))
    save_json(stage / "prepare_summary.json", dict(
        seed=args.seed, distal_bp=cutoff, p_threshold=alpha, final_minimum_cell=minimum,
        samples=patterns.n, graph_distance_identity=graph,
        graph_distance_verification=dict(mode=mode, settings_sources=distance_sources,
                                         replayed_pairs=len(replay), kmer_length=graph["k"],
                                         discovery_cutoff=scanner_cutoff),
        map_gene_pairs=len(all_gene_cases), eligible_allele_gene_pairs=len(eligible_cases),
        case_selection="allele_resolved_then_sampled", selected_case_gene_pairs=len(genes),
        typed_case_gene_pairs=len(all_cases), controls_per_case=args.controls,
        control_scoring=scoring, matched_sets=len(matched)//(args.controls+1), exclusions=exclusions,
        matching=dict(frequency_caliper=args.frequency_caliper, gene_frequency_caliper=args.gene_frequency_caliper,
                      connected_caliper=args.connected_caliper, distance_ratio=args.distance_ratio,
                      lineage_caliper=args.lineage_caliper, publication_ratio=args.publication_ratio,
                      opportunity_ratio=args.opportunity_ratio, draws_per_endpoint=args.draws_per_endpoint,
                      witnesses_per_case=args.witnesses_per_case,
                      publication_matching=bool(args.gene_context), shared_endpoint_proposal=True),
        sources=[dict(path=str(p.resolve()), sha256=digest(p)) for p in sources]))


def typing_detail(locus, entry, patterns, sequences, members, proteins, map_status):
    kind, gene, hits = entry["unitig_class"], entry["gene"], entry["hits"]
    result = dict(unitig=locus, gene=gene, unitig_class=kind, reason=kind)
    if not hits:
        result["reason"] = map_status.get(locus, "no_resolved_mapping").lower()
    elif kind == "intergenic_proximity":
        result["reason"] = "proximal_without_verified_target"
    elif kind != "intergenic" and not fully_coding(hits):
        result["reason"] = "mixed_or_partial_cds_overlap"
    elif kind != "intergenic" and gene not in members:
        result["reason"] = "cluster_missing_in_panaroo"
    elif kind != "intergenic":
        unitig_carriers = {sample for sample, present in zip(patterns.samples, patterns.present(locus)) if present}
        carriers = members[gene]
        exact, missing, multicopy = observed_cds_states(sequences[locus], carriers, proteins)
        unknown = missing | multicopy
        present_without_cluster = unitig_carriers - carriers.keys()
        present_without_exact_cds = (unitig_carriers & carriers.keys()) - exact.keys() - unknown
        exact_cds_without_unitig = exact.keys() - unitig_carriers
        result.update(unitig_carriers=len(unitig_carriers), cluster_carriers=len(carriers),
                      present_without_cluster=len(present_without_cluster),
                      present_without_exact_cds=len(present_without_exact_cds),
                      exact_cds_without_unitig=len(exact_cds_without_unitig),
                      missing_cds=len(missing), multicopy=len(multicopy),
                      unitig_present_missing_or_multicopy=len(unitig_carriers & unknown))
        if kind == "unresolved":
            reasons = {
                "unitig_present_outside_cluster": present_without_cluster,
                "unitig_present_without_matching_cds": present_without_exact_cds,
                "matching_cds_without_unitig": exact_cds_without_unitig,
                "missing_cds_records": missing,
                "multiple_cluster_features": multicopy}
            result["reason"] = "|".join(k for k, s in reasons.items() if s) or "unresolved_coding"
    return result


def audit_typing(run, prepare_manifest):
    """Explain case eligibility using the frozen panel and its original inputs."""
    stage = run / "prepare"
    arguments = json.loads(prepare_manifest.read_text(encoding="utf-8"))["arguments"]
    named_paths = ("root", "results", "work", "fasta", "unitigs", "panaroo", "gene_data")
    config = SimpleNamespace(**{k: Path(arguments[k]) if arguments.get(k) else None for k in named_paths})
    work, _, unitigs, panaroo, gene_data = prepare_inputs(config)
    patterns = Patterns(work, config.results)
    if expected := patterns.info.get("products", {}).get("patterns.bin"):
        if digest(work / "patterns.bin") != expected:
            raise ValueError("Discovery patterns.bin differs from its recorded checksum")
    summary = json.loads((stage / "prepare_summary.json").read_text(encoding="utf-8"))
    frozen_hashes = {d["path"]: d["sha256"] for d in summary["sources"]}
    for source in (unitigs, panaroo, gene_data, config.results / "unitigs.tsv.gz"):
        expected = frozen_hashes.get(str(source.resolve()))
        if not expected or digest(source) != expected:
            raise ValueError(f"Typing audit input differs from the prepared panel: {source}")

    grouped = defaultdict(list)
    for row in table(stage / "pair_support.tsv", ("pair_id", "u", "v", "u_gene", "v_gene")):
        grouped[pair_key(row["u_gene"], row["v_gene"])].append(row)
    if summary.get("case_selection") == "allele_resolved_then_sampled":
        selected = [(row["gene_a"], row["gene_b"]) for row in
                    table(stage / "cases.tsv", ("gene_a", "gene_b"))]
        eligible_classes = {"coding_allele"}
    else:
        selected = sorted(grouped)
        random.Random(summary["seed"]).shuffle(selected)
        selected = selected[:summary["selected_case_gene_pairs"]]
        eligible_classes = TYPED_UNITIG_CLASSES
    limits = summary["matching"]["witnesses_per_case"] or math.inf
    supports = {g: sorted(grouped[g], key=lambda r: (int(r["u"]), int(r["v"]))) for g in selected}
    loci = {int(row[side]) for rows in supports.values() for row in rows for side in ("u", "v")}
    unitig_map = json.loads((stage / "unitig_map.json").read_text(encoding="utf-8"))
    regions = {i: unitig_map[str(i)] for i in loci}
    statuses = {}
    if (status_path := stage / "annotation/annotation_status.tsv").is_file():
        statuses = {int(row["locus"]): row["status"] for row in table(status_path, ("locus", "status"))
                    if int(row["locus"]) in regions}
    members = panaroo_members(panaroo, set(patterns.samples), {r["gene"] for r in regions.values() if r["gene"]})
    proteins = panaroo_sequences(gene_data, members)
    sequences = read_unitig_sequences(unitigs, loci)
    details = {i: typing_detail(i, regions[i], patterns, sequences, members, proteins, statuses) for i in sorted(loci)}
    typing_reasons, witness_rows, typed_first, typed_any = Counter(), [], 0, 0

    for rows in supports.values():
        case_reasons, eligible_ordinals = set(), []
        for number, row in enumerate(rows, 1):
            endpoints = [details[int(row[side])] for side in ("u", "v")]
            agreeing = all(info["gene"] == row[f"{side}_gene"] for side, info in zip(("u", "v"), endpoints))
            eligible = agreeing and all(info["unitig_class"] in eligible_classes for info in endpoints)
            if eligible:
                eligible_ordinals.append(number)
            for side, info in zip(("u", "v"), endpoints):
                if number <= limits and info["unitig_class"] not in eligible_classes:
                    case_reasons.update(info["reason"].split("|"))
                if number <= limits and info["gene"] != row[f"{side}_gene"]:
                    case_reasons.add("map_gene_mismatch")
                witness_rows.append(dict(pair_id=row["pair_id"], witness=number,
                                         tried_in_prepare=int(number <= limits), eligible_witness=int(eligible),
                                         endpoint=side, expected_gene=row[f"{side}_gene"], **info))
        typed_any += bool(eligible_ordinals)
        if eligible_ordinals and eligible_ordinals[0] <= limits:
            typed_first += 1
        else:
            typing_reasons.update(case_reasons)

    fields = ("pair_id", "witness", "tried_in_prepare", "eligible_witness", "endpoint", "expected_gene",
              "unitig", "gene", "unitig_class", "reason", *TYPING_COUNT_FIELDS)
    qc = list(table(stage / "matching_qc.tsv", ("proposed", "comparable", "distal_comparable", "retained")))
    outcome = dict(selected_case_gene_pairs=len(selected), typed_among_tried_witnesses=typed_first,
                   typed_among_all_saved_witnesses=typed_any, prepared_typed_case_gene_pairs=summary["typed_case_gene_pairs"],
                   excluded_case_reasons=dict(typing_reasons.most_common()), matched_sets=summary["matched_sets"],
                   cases_with_comparable_controls=sum(int(row["comparable"]) > 0 for row in qc),
                   cases_with_distal_comparable_controls=sum(int(row["distal_comparable"]) > 0 for row in qc))
    if typed_first != summary["typed_case_gene_pairs"]:
        raise ValueError("Saved case typing audit could not reproduce the prepared case count")
    write_table(stage / "typing_qc.tsv", fields, witness_rows)
    save_json(stage / "typing_qc.json", outcome)
    print(json.dumps(outcome, indent=2))
