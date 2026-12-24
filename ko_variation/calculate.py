"""Phylogeny-adjusted tests and threshold-independent gap evidence for a reconstructed dataset."""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import closing
import csv
import gzip
from importlib.metadata import version
import math
from pathlib import Path
import time

from .memory_budget import guard_blas_environment
guard_blas_environment()
import numpy as np
import scipy
from threadpoolctl import threadpool_limits

from . import locus_models as models
from .dataset import dataset, file_rows, fingerprints, output_dir, read_json
from .discovery_execution import batches, bounded_map, process_pool
from .discovery_store import atomic_json, connect, digest, write_gzip
from .kinship import build_tree_covariance
from .locus_results import evidence, expanded


COLUMNS = ["predictor_locus", "response_locus", "predictor_pattern", "response_pattern",
           "p_exact", "p_lower", "p_upper", "min_gap_bp", "co_present", "measured", "unknown",
           "unchecked", "missing_call_samples", "inferred_samples"]


def prepare(args, manifest, work):
    ready = work / "prepared.json"
    if ready.exists():
        info = read_json(ready)
        for key, expected in info["files"].items():
            if digest(work / key) != expected:
                raise ValueError(f"Changed calculation checkpoint: {key}")
        return info["counts"]
    samples = manifest["samples"]
    n, width = len(samples), manifest["loci"]
    shape = width, n
    calls = np.lib.format.open_memmap(work/"calls.npy", "w+", dtype="i1", shape=shape)
    packed = [np.memmap(args.input/name, dtype="u1", mode="r", shape=(width, (n+7)//8))
              for name in ("presence.bin", "missing.bin")]
    for first in range(0, width, 4096):
        section = slice(first, first+4096)
        present, missing = [np.unpackbits(m[section], axis=1, count=n) for m in packed]
        calls[section] = np.where(missing, -1, present)
    calls.flush()
    np.save(work/"covariance.npy", build_tree_covariance(args.tree, samples).K)
    info = models.index_patterns(work, args.out, samples, args.min_maf)
    paths = [*work.glob("*.npy"), work/"complete.fa"]
    atomic_json(ready, dict(counts=info, files={p.name: digest(p) for p in paths}))
    return info


def scan(args, work, info, db, pool):
    possible = math.comb(info["patterns"], 2)
    if not possible:
        raise ValueError("Fewer than two retained variable patterns")
    family = args.bonferroni_tests if args.bonferroni_tests is not None else possible
    if family < possible:
        raise ValueError(f"The hypothesis family must include all {possible} pattern pairs")
    print(f"[calculate] {possible:,} pairs, {info['complete_patterns']:,} complete patterns", flush=True)
    complete = models.scan_complete(args, work, family, info["complete_patterns"])
    models.scan_partial(db, pool, args, work, args.alpha/family)
    tested, eligible = db.execute("SELECT coalesce(sum(n),0),coalesce(sum(eligible),0) FROM scanned").fetchone()
    if tested != possible-math.comb(info["complete_patterns"], 2):
        raise RuntimeError("Incomplete pair coverage")
    write_gzip(args.out/"incomplete_failures.tsv.gz", ["predictor_pattern", "response_pattern", "status"],
               db.execute("SELECT u,v,status FROM failures ORDER BY v,u"))
    return dict(bonferroni_tests=family, raw_p_threshold=args.alpha/family, incomplete_pairs=tested,
                incomplete_eligible=eligible, incomplete_failed=db.execute("SELECT count(*) FROM failures").fetchone()[0],
                complete_search=args.search, complete_unqueried=complete.get("unqueried_pairs", 0),
                complete_decisions=complete.get("counts_by_final_decision", {}))


def measure(folder, work, db):
    """Stream measurements once. A consensus assignment never provides a measured gap."""
    calls = np.load(work/"calls.npy", mmap_mode="r")
    patterns = np.load(work/"patterns.npy", mmap_mode="r")
    lengths = np.load(folder/"lengths.npy")
    circles = np.load(folder/"circles.npy")
    with gzip.open(folder/"samples.tsv.gz", "rt", encoding="utf8") as stream:
        skipped = np.array([int(r["unchecked"]) for r in csv.DictReader(stream, delimiter="\t")], dtype=bool)
    # Unitig-major catalogue arrives in blocks. Use a disk-backed coordinate index.
    chrom = np.memmap(work/"contig.tmp", mode="w+", shape=calls.shape, dtype="i4")
    pos = np.memmap(work/"start.tmp", mode="w+", shape=calls.shape, dtype="i8")
    chrom[:] = -1
    chrom[:, skipped] = -2
    for rows in file_rows(folder/"occurrences.bin"):
        rows = rows[(rows["locus"] >= 0) & (rows["evidence"] != 3)]
        key = rows["locus"], rows["sample"]
        chrom[key], pos[key] = rows["contig"], rows["start"]
    count = 0
    for batch in batches(expanded(work, db, patterns), 512):
        u, v = np.array([pair[:2] for pair in batch]).T
        hits = evidence(calls, chrom, pos, lengths, circles, u, v, 0)
        inferred = (((calls[u] == 1) & (chrom[u] < 0)) | ((calls[v] == 1) & (chrom[v] < 0))).sum(1)
        for pair, item, n in zip(batch, hits, inferred):
            _, gap, *coverage = item
            yield (*pair, gap, *coverage, n)
        count += len(batch)
        if count % 262144 == 0:
            print(f"[calculate] {count:,} significant locus pairs measured", flush=True)


def export(args, db, pool, path):
    counts, fits = Counter(), Counter()
    fitted = 0

    def rows():
        nonlocal fitted
        with gzip.open(path, "rt", newline="", encoding="utf8") as handle:
            reader = csv.reader(handle, delimiter="\t")
            if next(reader) != COLUMNS:
                raise ValueError("Incompatible distance evidence")
            for batch in batches(reader, 1024):
                statuses = ["UNRESOLVED" if not row[7] else "LOCAL" if int(row[7]) <= args.distal_bp
                            else "DISTAL" for row in batch]
                keys = [(int(row[2]), int(row[3])) for row in batch]
                cache = dict.fromkeys(k for k, status in zip(keys, statuses) if status == "DISTAL")
                for key in cache:
                    cache[key] = db.execute("SELECT beta,status,method FROM effects WHERE u=? AND v=?", key).fetchone()
                pending = (key for key, val in cache.items() if val is None)
                for records in batches(bounded_map(pool, models.effect, pending, args.threads, ordered=False), 16):
                    with db:
                        db.executemany("INSERT INTO effects VALUES(?,?,?,?,?)", records)
                    fitted += len(records)
                    for u, v, beta, status, method in records:
                        cache[u, v] = beta, status, method
                for row, key, status in zip(batch, keys, statuses):
                    counts[status] += 1
                    if status == "DISTAL":
                        value, result, method = cache[key]
                        fits[result] += 1
                    else:
                        value, result, method = None, "SKIPPED_"+status, "NONE"
                    yield (*row, status, value, result, method)

    write_gzip(args.out/"associations.tsv.gz", COLUMNS+["distance_status", "beta", "beta_status", "beta_method"], rows())
    write_gzip(args.out/"effect_sizes.tsv.gz", ["predictor_pattern", "response_pattern", "beta", "status", "method"],
               db.execute("SELECT u,v,beta,status,method FROM effects ORDER BY v,u"))
    return dict(distance_counts=dict(counts), beta_status=dict(fits), new_fits=fitted,
                cached_effect_methods=dict(db.execute("SELECT method,count(*) FROM effects GROUP BY method")))


def run(args, manifest, identity):
    work = args.out/"checkpoints"
    work.mkdir(exist_ok=True)
    evidence_path = args.out/"distance_evidence.tsv.gz"
    stage = work/"measured.json"
    start = time.monotonic()
    with closing(connect(work/"calculation.sqlite")) as db:
        db.executescript("""
        CREATE TABLE IF NOT EXISTS scanned(v INTEGER,start INTEGER,n INTEGER,eligible INTEGER,
                                          PRIMARY KEY(v,start)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS partial_hits(u INTEGER,v INTEGER,p REAL,PRIMARY KEY(v,u)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS failures(u INTEGER,v INTEGER,status TEXT,PRIMARY KEY(v,u)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS effects(u INTEGER,v INTEGER,beta REAL,status TEXT,method TEXT,
                                          PRIMARY KEY(v,u)) WITHOUT ROWID;
        """)
        info = prepare(args, manifest, work)
        prepared = time.monotonic()
        init = (work, args.tree, manifest["samples"], args.null_backend == "tree", args.effect_backend == "tree")
        with process_pool(args.threads, models.initialize, init) as pool:
            reused = stage.exists()
            if reused:
                saved = read_json(stage)
                if saved["digest"] != digest(evidence_path):
                    raise ValueError("Distance evidence changed since measurement")
                summary = saved["summary"]
                searched = prepared
                print("[calculate] reusing significance and physical gaps", flush=True)
            else:
                summary = scan(args, work, info, db, pool)
                searched = time.monotonic()
                write_gzip(evidence_path, COLUMNS, measure(args.input, work, db))
                atomic_json(stage, dict(summary=summary, digest=digest(evidence_path)))
                for name in ("start.tmp", "contig.tmp"):
                    (work/name).unlink()
            measured = time.monotonic()
            effects = export(args, db, pool, evidence_path)
    summary.update(info, **effects, samples=len(manifest["samples"]), distal_bp=args.distal_bp,
                   dataset=identity["dataset"], reused_distances=reused,
                   associations_digest=digest(args.out/"associations.tsv.gz"),
                   seconds=dict(prepare=prepared-start, search=searched-prepared, distance=measured-searched,
                                export_and_effects=time.monotonic()-measured),
                   limitation="Unknown or unchecked placements may conceal proximity.")
    atomic_json(args.out/"calculation_summary.json", summary)
    print(f"[calculate] {summary['distance_counts']} | {effects['new_fits']} new effect attempts")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("input", "tree", "out"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--min-maf", type=float, default=.05)
    p.add_argument("--min-cell-count", type=int, default=20)
    p.add_argument("--alpha", type=float, default=.05)
    p.add_argument("--bonferroni-tests", type=int)
    p.add_argument("--distal-bp", type=int, default=10000)
    p.add_argument("--search", choices=("exhaustive", "hierarchy"), default="exhaustive",
                   help="Hierarchy can miss associations and only screens complete patterns")
    p.add_argument("--null-backend", choices=("dense", "tree"), default="dense")
    p.add_argument("--effect-backend", choices=("dense", "tree"), default="dense")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--memory-gb", type=float, help="Complete-pattern search only")
    p.add_argument("--resume", action="store_true")
    args = p.parse_args(argv)
    if (min(args.min_cell_count, args.distal_bp) < 0 or args.threads < 1 or
            not 0 <= args.min_maf <= .5 or not 0 < args.alpha < 1 or
            args.memory_gb is not None and not .25 <= args.memory_gb < math.inf):
        p.error("Invalid statistical or resource settings")
    tree = "tree" in (args.null_backend, args.effect_backend)
    if tree:
        from .tree_null import compiled_contrasts
        if compiled_contrasts is None:
            p.error("Install the tree extra for compiled tree calculations")
    manifest = dataset(args.input)
    if len(manifest["samples"]) < 4:
        p.error("At least four samples required")
    settings = {k: v for k, v in vars(args).items() if k not in
                ("input", "tree", "out", "threads", "memory_gb", "resume", "distal_bp")}
    identity = dict(dataset=digest(args.input/"manifest.json"), tree=digest(args.tree),
                    settings=settings, numpy=np.__version__, scipy=scipy.__version__,
                    numba=version("numba") if tree else None,
                    code=fingerprints("dataset", "calculate", "locus_models", "locus_results", "discovery",
                                      "glmm", "kinship", "discovery_store", "discovery_score", "discovery_search",
                                      "discovery_nulls", "coarse_screen", "tree_score", "tree_null", "locus_tree"))
    with output_dir(args.out, "calculation", identity, args.resume), threadpool_limits(limits=1):
        run(args, manifest, identity)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
