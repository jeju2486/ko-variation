"""KOVAR Tool 1: phylogeny-adjusted association tests on DBG cleaner input.

Also accepts a legacy reconstructed unitig dataset.
"""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import closing
import csv
import gzip
from importlib.metadata import version
import math
from pathlib import Path
from time import perf_counter as clock

from .memory_budget import guard_blas_environment
guard_blas_environment()
import numpy as np
import scipy
from threadpoolctl import threadpool_limits

from . import locus_models as models
from . import locus_index, bounded_loci
from .dataset import REVISIONS, version_option, calculation_dataset, dataset_key, file_rows, fingerprints, output_dir, read_json
from .discovery_execution import batches, bounded_map, process_pool
from .discovery_store import atomic_json, connect, digest, write_gzip
from .distance_checkpoint import write_distances
from .kinship import build_tree_covariance
from .locus_results import evidence, expanded


COLUMNS = ["predictor_locus", "response_locus", "predictor_pattern", "response_pattern",
           "p_exact", "p_lower", "p_upper", "min_gap_bp", "co_present", "measured", "unknown",
           "unchecked", "missing_call_samples", "inferred_samples"]


def prepare(args, manifest, work, timing):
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
    packed_shape = (width, (n+7)//8)
    present = np.memmap(args.input/"presence.bin", "u1", "r", shape=packed_shape)
    if args.masked_calls:
        missing = np.memmap(args.input/"missing.bin", "u1", "r", shape=packed_shape)
    for first in range(0, width, 4096):
        section = slice(first, first+4096)
        calls[section] = np.unpackbits(present[section], axis=1, count=n)
        if args.masked_calls:
            mask = np.unpackbits(missing[section], axis=1, count=n)
            calls[section][mask.astype(bool)] = -1
    calls.flush()
    np.save(work/"covariance.npy", build_tree_covariance(args.tree, samples).K)
    info = models.index_patterns(work, args.out, samples, args.min_maf,
                                 write_fasta=args.search != "bounded")
    if args.search == "bounded" or args.effect_backend == "neighbour":
        tick = clock()
        masks = bounded_loci.prepare(args.input, work, "similar_loci.npy" in manifest["products"],
                                    args.min_cell_count if args.search == "bounded" else None,
                                    binary=not args.masked_calls)
        timing["index_build"] = clock()-tick
        if masks is not None:
            info["active_mask_summary"] = masks
    paths = list(work.glob("*.npy"))
    if args.search != "bounded":
        paths.append(work/"complete.fa")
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
    if args.search == "bounded":
        return dict(bonferroni_tests=family, raw_p_threshold=args.alpha/family,
                    **bounded_loci.scan(db, pool, args, work, info["patterns"], args.alpha/family))
    complete = models.scan_complete(args, work, family, info["complete_patterns"])
    models.scan_partial(db, pool, args, work, args.alpha/family)
    tested, eligible, cells, nulls, direct = db.execute(
        "SELECT coalesce(sum(n),0),coalesce(sum(eligible),0),total(cell_s),total(null_s),total(direct_s) "
        "FROM scanned").fetchone()
    if tested != possible-math.comb(info["complete_patterns"], 2):
        raise RuntimeError("Incomplete pair coverage")
    write_gzip(args.out/"incomplete_failures.tsv.gz", ["predictor_pattern", "response_pattern", "status"],
               db.execute("SELECT u,v,status FROM failures ORDER BY v,u"))
    complete_times = Counter(complete.get("runtime_totals", {}))
    complete_times.update(complete.get("prefit_runtime_totals", {}))
    return dict(bonferroni_tests=family, raw_p_threshold=args.alpha/family, incomplete_pairs=tested,
                search_worker_seconds=dict(null=nulls+complete_times["null_fit_worker_seconds"],
                                           eligibility=cells+complete_times["decode_and_eligibility_worker_seconds"],
                                           direct=direct+complete_times["exact_worker_seconds"],
                                           bounds=complete_times["bounds_worker_seconds"]),
                incomplete_eligible=eligible, incomplete_failed=db.execute("SELECT count(*) FROM failures").fetchone()[0],
                complete_search=args.search, complete_unqueried=complete.get("unqueried_pairs", 0),
                coarse_screen=complete.get("coarse_screen"),
                hierarchy_metrics=complete.get("hierarchy_metrics", {}),
                complete_decisions=complete.get("counts_by_final_decision", {}))


def measure(folder, work, db, indexed=None, skip=0, timing=None):
    """Stream measurements once. A consensus assignment never provides a measured gap."""
    calls = np.load(work/"calls.npy", mmap_mode="r")
    patterns = np.load(work/"patterns.npy", mmap_mode="r")
    pairs = expanded(work, db, patterns, skip)
    lengths = np.load(folder/"lengths.npy")
    circles = np.load(folder/"circles.npy")
    with gzip.open(folder/"samples.tsv.gz", "rt", encoding="utf8") as stream:
        skipped = np.array([int(r["unchecked"]) for r in csv.DictReader(stream, delimiter="\t")], dtype=bool)
    if indexed is None:
        indexed = (folder/"placed.bin").exists()
    if timing is None:
        timing = Counter()
    if indexed:
        query = locus_index.indexed_gaps(folder, calls.shape, lengths, circles, skipped)
    else:
        query = legacy_query(folder, work, calls, lengths, circles, skipped)
    count = skip
    for batch in batches(pairs, 512):
        tick = clock()
        u, v = np.array([pair[:2] for pair in batch]).T
        results = query(u, v) if indexed else list(query(u, v))
        timing["gap_queries"] += clock()-tick
        for pair, data in zip(batch, results, strict=True):
            yield (*pair, *data)
        count += len(batch)
        if count % 262144 == 0:
            print(f"[calculate] {count:,} significant locus pairs measured", flush=True)


def legacy_query(folder, work, calls, lengths, circles, skipped):
    # Unitig-major catalogue arrives in blocks. Use a disk-backed coordinate index.
    chrom = np.memmap(work/"contig.tmp", mode="w+", shape=calls.shape, dtype="i4")
    pos = np.memmap(work/"start.tmp", mode="w+", shape=calls.shape, dtype="i8")
    chrom[:] = -1
    chrom[:, skipped] = -2
    for rows in file_rows(folder/"occurrences.bin"):
        rows = rows[(rows["locus"] >= 0) & (rows["evidence"] != 3)]
        key = rows["locus"], rows["sample"]
        chrom[key], pos[key] = rows["contig"], rows["start"]
    # Distance uncertainty always follows the original placement evidence.
    missing = np.memmap(folder/"missing.bin", "u1", "r", shape=(len(calls), (calls.shape[1]+7)//8))

    def query(u, v):
        masks = np.unpackbits(missing[np.stack((u, v))], axis=2, count=calls.shape[1])
        hits = evidence(calls, chrom, pos, lengths, circles, u, v, 0, masks=masks)
        inferred = (((calls[u] == 1) & (chrom[u] < 0)) | ((calls[v] == 1) & (chrom[v] < 0))).sum(1)
        for item, n in zip(hits, inferred, strict=True):
            _, gap, *coverage = item
            yield gap, *coverage, n
    return query


def distance_rows(path, cutoff):
    with gzip.open(path, "rt", newline="", encoding="utf8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        if next(reader) != COLUMNS:
            raise ValueError("Incompatible distance evidence")
        for row in reader:
            status = "UNRESOLVED" if not row[7] else "LOCAL" if int(row[7]) <= cutoff else "DISTAL"
            yield row, status, (int(row[2]), int(row[3]))


def neighbour_groups(db, scope, order):
    """Recreate whole jobs on resume, including the positions of cached predictors."""
    v = -1
    while True:
        v, = db.execute("SELECT min(v) FROM effects WHERE scope=? AND v>?", (scope, v)).fetchone()
        if v is None:
            break
        pending = dict(db.execute("SELECT u,status='PENDING' FROM effects WHERE scope=? AND v=?", (scope, v)))
        if not any(pending.values()):
            continue
        for group in batches(sorted(pending, key=order.__getitem__), 128):
            todo = sum(pending[u] for u in group)
            if todo == len(group):
                yield v, group
            elif todo:
                raise ValueError("Partially committed effect group")


def fit_neighbours(args, db, pool, path, timing):
    # Use the existing result table as a disk-backed set of distinct distal pattern
    # pairs. A pair may expand to both local and distal loci, in any file order.
    scope = args.distal_bp
    tick = clock()
    state = db.execute("SELECT complete FROM indexed_cutoffs WHERE scope=?", (scope,)).fetchone()
    if state and state[0]:
        return 0
    if state is None:
        keys = ((scope, *key) for _, status, key in distance_rows(path, scope) if status == "DISTAL")
        for batch in batches(keys, 16384):
            with db:
                db.executemany("INSERT OR IGNORE INTO effects(scope,u,v,status) VALUES(?,?,?,'PENDING')", batch)
        with db:
            db.execute("INSERT INTO indexed_cutoffs VALUES(?,0)", (scope,))
    order = np.argsort(np.load(args.out/"checkpoints"/"sorted_patterns.npy"))
    timing["effect_index"] = clock()-tick
    tick = clock()
    jobs = neighbour_groups(db, scope, order)
    fitted = 0
    for records in bounded_map(pool, models.neighbour_job, jobs, args.threads, ordered=False):
        with db:
            db.executemany("UPDATE effects SET beta=?,status=?,method=?,anchor=?,k=?,error=? "
                           "WHERE scope=? AND u=? AND v=?",
                           ((*result, scope, u, v) for u, v, *result in records))
        fitted += len(records)
    # A restart after the last job but before this commit just scans cached groups.
    with db:
        db.execute("UPDATE indexed_cutoffs SET complete=1 WHERE scope=?", (scope,))
    timing["effect_jobs"] = clock()-tick
    return fitted


EXPORT_ROWS = 1024


def export(args, db, pool, path, timing):
    counts, fits = Counter(), Counter()
    neighbour = args.effect_backend == "neighbour"
    scope = args.distal_bp if neighbour else -1
    fitted = fit_neighbours(args, db, pool, path, timing) if neighbour else 0
    provenance = ["anchor_predictor", "changed_samples", "audit_abs_error"]

    def rows():
        nonlocal fitted
        for batch in batches(distance_rows(path, args.distal_bp), EXPORT_ROWS):
            cache = dict.fromkeys(key for _, status, key in batch if status == "DISTAL")
            for key in cache:
                cache[key] = db.execute("SELECT beta,status,method,anchor,k,error FROM effects "
                                        "WHERE scope=? AND u=? AND v=?", (scope, *key)).fetchone()
            if not neighbour and cache:
                pending = [key for key, val in cache.items() if val is None]
                tick = clock()
                jobs = bounded_map(pool, models.effect, pending, args.threads, ordered=False)
                for records in batches(jobs, 16):
                    with db:
                        db.executemany("INSERT INTO effects VALUES(?,?,?,?,?,?,NULL,NULL,NULL)",
                                       ((scope, *r) for r in records))
                    fitted += len(records)
                    for u, v, *result in records:
                        cache[u, v] = (*result, None, None, None)
                timing["effect_jobs"] += clock()-tick
            for row, status, key in batch:
                counts[status] += 1
                if status == "DISTAL":
                    if cache[key] is None or cache[key][1] == "PENDING":
                        raise ValueError("Missing effect result")
                    value, result, method, *details = cache[key]
                    fits[result] += 1
                else:
                    value, result, method = None, "SKIPPED_"+status, "NONE"
                    details = (None, None, None)
                yield (*row, status, value, result, method, *details)

    write_gzip(args.out/"associations.tsv.gz", COLUMNS+["distance_status", "beta", "beta_status",
               "beta_method"]+provenance, rows())
    write_gzip(args.out/"effect_sizes.tsv.gz", ["predictor_pattern", "response_pattern", "beta", "status",
               "method"]+provenance, db.execute("SELECT u,v,beta,status,method,anchor,k,error FROM effects "
                                               "WHERE scope=? ORDER BY v,u", (scope,)))
    audited, mae, maximum = db.execute("SELECT count(error),avg(error),max(error) FROM effects WHERE scope=?",
                                       (scope,)).fetchone()
    methods = dict(db.execute("SELECT method,count(*) FROM effects WHERE scope=? GROUP BY method", (scope,)))
    attempted = sum(methods.values())
    approximated = methods.get("NEIGHBOUR", 0)
    return dict(distance_counts=dict(counts), beta_status=dict(fits), new_fits=fitted,
                audit=dict(compared=audited, mean_abs_error=mae, max_abs_error=maximum),
                cached_effect_methods=methods,
                effect_reuse=dict(distinct_pairs=attempted, approximated=approximated,
                                  approximation_fraction=approximated/attempted if attempted else None,
                                  repeated_distal_rows=counts["DISTAL"]-attempted if neighbour else None))


def run(args, manifest, identity, started):
    work = args.out/"checkpoints"
    work.mkdir(exist_ok=True)
    evidence_path = args.out/"distance_evidence.tsv.gz"
    stage = work/"measured.json"
    start = clock()
    timing = Counter(input_validation=start-started, index_build=0., gap_queries=0.,
                     effect_index=0., effect_jobs=0.)
    with closing(connect(work/"calculation.sqlite")) as db:
        db.executescript("""
        CREATE TABLE IF NOT EXISTS scanned(v INTEGER,start INTEGER,n INTEGER,eligible INTEGER,
                                          cell_s REAL,null_s REAL,direct_s REAL,
                                          PRIMARY KEY(v,start)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS partial_hits(u INTEGER,v INTEGER,p REAL,PRIMARY KEY(v,u)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS failures(u INTEGER,v INTEGER,status TEXT,PRIMARY KEY(v,u)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS indexed_cutoffs(scope INTEGER PRIMARY KEY,complete INTEGER NOT NULL);
        CREATE TABLE IF NOT EXISTS effects(scope INTEGER,u INTEGER,v INTEGER,beta REAL,status TEXT,
                                    method TEXT,anchor INTEGER,k INTEGER,error REAL,
                                    PRIMARY KEY(scope,v,u)) WITHOUT ROWID;
        """)
        info = prepare(args, manifest, work, timing)
        prepared = clock()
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
                searched = clock()
                def remaining(skip):
                    return measure(args.input, work, db, "placed.bin" in manifest["products"], skip, timing)
                summary["distance_rows"], checksum = write_distances(
                    evidence_path, work/"distance_progress.json", COLUMNS, remaining)
                atomic_json(stage, dict(summary=summary, digest=checksum))
                for name in ("start.tmp", "contig.tmp"):
                    (work/name).unlink(missing_ok=True)
            measured = clock()
            effects = export(args, db, pool, evidence_path, timing)
            exported = clock()
    hashes = {key:digest(args.out/name) for key,name in
              (("associations_digest","associations.tsv.gz"), ("effects_digest","effect_sizes.tsv.gz"))}
    finished = clock()
    timing.update(prepare=prepared-start-timing["index_build"], search=searched-prepared,
                  distance_io_and_expansion=measured-searched-timing["gap_queries"],
                  export_io=exported-measured-timing["effect_jobs"]-timing["effect_index"],
                  shutdown_and_hashes=finished-exported)
    summary.update(info, **effects, call_policy="masked" if args.masked_calls else "binary",
                   samples=len(manifest["samples"]), distal_bp=args.distal_bp,
                   dataset=identity["dataset"], reused_distances=reused,
                   **hashes, wall_seconds=dict(timing), elapsed_seconds=finished-started,
                   seconds=dict(prepare=prepared-start, search=searched-prepared, distance=measured-searched,
                                export_and_effects=finished-measured),
                   limitation="Unknown or unchecked placements may conceal proximity.")
    atomic_json(args.out/"calculation_summary.json", summary)
    print("[calculate] elapsed seconds | " + " | ".join(f"{k}={v:.3f}" for k,v in timing.items()))
    print(f"[calculate] {summary['distance_counts']} | {effects['new_fits']} new effect attempts")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    version_option(p)
    for key in ("input", "tree", "out"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--features", choices=("profiles", "profiles-with-snps", "alleles"),
                   default=argparse.SUPPRESS,
                   help="DBG cleaner only. With analysis/ test carriage and allele profiles by default. "
                        "Use profiles-with-snps for revision 2 or alleles for legacy full alleles.")
    p.add_argument("--masked-calls", action="store_true",
                   help="Use legacy pairwise missingness for comparison or revision 1 resume.")
    p.add_argument("--min-maf", type=float, default=.05)
    p.add_argument("--min-cell-count", type=int, default=20)
    p.add_argument("--alpha", type=float, default=.05)
    p.add_argument("--bonferroni-tests", type=int)
    p.add_argument("--distal-bp", type=int, default=10000)
    p.add_argument("--mode", choices=("reference", "production"),
                   help="Reference uses exhaustive search and dense effects. Production uses bounded "
                        "search and neighbour effects. DBG cleaner inputs always use dense effects. "
                        "Production uses tree nulls for DBG cleaner profiles, dense otherwise.")
    p.add_argument("--search", choices=("exhaustive", "bounded", "hierarchy"),
                   help="Bounded uses conservative score bounds with full coverage. "
                        "Hierarchy uses representative screening and can miss associations.")
    p.add_argument("--coarse-screen", choices=("pc", "none"),
                   help="Hierarchy only. Rank coarse pairs with up to 40 tree PCs (default pc), "
                        "or visit all coarse pairs (none). Both retain representative gates.")
    p.add_argument("--coarse-retain", type=float,
                   help="Fraction of scorable coarse pairs retained by PC40 (default 0.10).")
    p.add_argument("--null-backend", choices=("dense", "tree"),
                   help="Default tree for DBG cleaner profiles, dense otherwise. Tree requires Numba.")
    p.add_argument("--effect-backend", choices=("dense", "tree", "neighbour"),
                   help="Neighbour uses audited approximate effects with full-fit fallback")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--memory-gb", type=float, help="Complete-pattern search only")
    restart = p.add_mutually_exclusive_group()
    restart.add_argument("--resume", action="store_true")
    restart.add_argument("--fresh", action="store_true", default=argparse.SUPPRESS,
                         help="Replace previous Option C calculation products after validating inputs")
    args = p.parse_args(argv)
    if args.mode and (args.search or args.null_backend or args.effect_backend):
        p.error("Use --mode alone or specify the individual search and backend options")
    production = args.mode == "production"
    args.search = args.search or ("bounded" if production else "exhaustive")
    if args.coarse_screen is not None and args.search != "hierarchy":
        p.error("--coarse-screen requires --search hierarchy")
    if args.coarse_retain is not None:
        if args.search != "hierarchy" or args.coarse_screen == "none" or not 0 < args.coarse_retain <= 1:
            p.error("--coarse-retain requires hierarchy with PC screening and a fraction in (0, 1]")
    from .cleaner import graph_folder
    cleaner = graph_folder(args.input)
    if not cleaner or args.mode == "reference":
        args.null_backend = args.null_backend or "dense"
    args.effect_backend = args.effect_backend or ("neighbour" if production and not cleaner else "dense")
    del args.mode  # Fingerprint the resolved settings, regardless of spelling.
    if (min(args.min_cell_count, args.distal_bp) < 0 or args.threads < 1 or
            not 0 <= args.min_maf <= .5 or not 0 < args.alpha < 1 or
            args.memory_gb is not None and not .25 <= args.memory_gb < math.inf):
        p.error("Invalid statistical or resource settings")
    if cleaner:
        from .conditional import run as run_conditional
        args.input = cleaner
        print("[Tool 1] Conditional association calculation", flush=True)
        return run_conditional(args)
    if hasattr(args, "features"):
        p.error("--features requires a DBG cleaner input")
    if hasattr(args, "fresh"):
        p.error("--fresh requires DBG cleaner profiles")
    tree = "tree" in (args.null_backend, args.effect_backend)
    if tree:
        from .tree_null import compiled_contrasts
        if compiled_contrasts is None:
            p.error("Tree calculations need Numba. Install with python -m pip install -e .")
    started = clock()
    use_order = args.search == "bounded" or args.effect_backend == "neighbour"
    manifest = calculation_dataset(args.input, args.masked_calls and use_order)
    if len(manifest["samples"]) < 4:
        p.error("At least four samples required")
    settings = {k: v for k, v in vars(args).items() if k not in
                ("input", "tree", "out", "threads", "memory_gb", "resume", "distal_bp")}
    # Earlier hierarchy runs implicitly used PC40 at 10%. Preserve their identities.
    if args.coarse_screen in (None, "pc"):
        del settings["coarse_screen"]
    if args.coarse_retain in (None, .10):
        del settings["coarse_retain"]
    if args.masked_calls:
        del settings["masked_calls"]  # Preserve the revision 1 contract.
    identity = dict(revision=1 if args.masked_calls else REVISIONS["calculation"], dataset=dataset_key(manifest),
                    manifest=digest(args.input/"manifest.json"), tree=digest(args.tree),
                    settings=settings, numpy=np.__version__, scipy=scipy.__version__,
                    numba=version("numba") if tree else None,
                    code=fingerprints("dataset", "calculate", "distance_checkpoint", "locus_index", "bounded_loci", "local_fit",
                                      "neighbour_effect", "locus_models", "locus_results", "discovery",
                                      "glmm", "kinship", "discovery_store", "discovery_score", "discovery_search",
                                      "discovery_nulls", "coarse_screen", "tree_score", "tree_null", "locus_tree"))
    with output_dir(args.out, "calculation", identity, args.resume), threadpool_limits(limits=1):
        run(args, manifest, identity, started)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
