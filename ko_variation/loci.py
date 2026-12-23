"""Position-aware KOVAR discovery with explicit missing calls and physical gaps."""
from __future__ import annotations

import argparse
from contextlib import closing
from importlib.metadata import version
import json
import math
from pathlib import Path
import sqlite3
import time

from .memory_budget import guard_blas_environment
guard_blas_environment()

import numpy as np
import scipy
from threadpoolctl import threadpool_limits

from . import locus_calls, locus_models, locus_results
from .discovery_execution import process_pool
from .discovery_store import atomic_json, connect, digest, records, write_gzip
from .kinship import build_tree_covariance


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", type=Path, required=True, help="Original sample-ID A/C pseudo-FASTA")
    p.add_argument("--unitigs", type=Path, required=True, help="Zero-based unitig ID and sequence")
    p.add_argument("--assemblies", type=Path, required=True,
                   help="TSV: sample, assembly, optional complete and circular columns")
    p.add_argument("--tree", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="New output directory")
    p.add_argument("--flank-bp", type=int, default=128, help="Maximum context in bases on each side")
    p.add_argument("--min-maf", type=float, default=.05)
    p.add_argument("--min-cell-count", type=int, default=20)
    p.add_argument("--alpha", type=float, default=.05)
    p.add_argument("--bonferroni-tests", type=int)
    p.add_argument("--distal-bp", type=int, default=10000)
    p.add_argument("--search", choices=("exhaustive", "hierarchy"), default="exhaustive",
                   help="Complete patterns only. Hierarchy is heuristic and may miss associations")
    p.add_argument("--null-backend", choices=("dense", "tree"), default="dense",
                   help="Working algebra for both complete and incomplete pattern tests")
    p.add_argument("--effect-backend", choices=("dense", "tree"), default="dense",
                   help="Full PQL effects. Experimental tree contrasts fall back to dense on failure")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--memory-gb", type=float, help="Working memory for the complete-pattern engine")
    p.add_argument("--display-sample", help="Order matrix axes by this sample (default first)")
    p.add_argument("--prepare-only", action="store_true")
    p.add_argument("--resume", action="store_true")
    return p


def identity(args, sources):
    excluded = {"threads", "out", "memory_gb", "prepare_only", "resume", "display_sample"}
    settings = {k: str(v.resolve()) if isinstance(v, Path) else v
                for k, v in vars(args).items() if k not in excluded}
    modules = ("loci", "locus_calls", "locus_models", "locus_results", "locus_tree", "glmm", "kinship",
               "discovery_store", "discovery", "discovery_score", "discovery_search",
               "discovery_nulls", "coarse_screen", "tree_score", "tree_null")
    return dict(settings=settings, code={m: digest(Path(__file__).with_name(m+".py")) for m in modules},
                inputs={k: digest(getattr(args, k)) for k in ("fasta", "unitigs", "tree", "assemblies")},
                assemblies={s: digest(p) if p else None for s, (p, _, _) in sources.items()},
                numpy=np.__version__, scipy=scipy.__version__, matcher=version("pyahocorasick"),
                numba=version("numba") if "tree" in (args.null_backend, args.effect_backend) else None)


def prepare(args, samples, sources, work):
    ready = work / "prepared.json"
    if ready.exists():
        info = json.loads(ready.read_text())
        for name, expected in info["products"].items():
            if digest(args.out / name) != expected:
                raise ValueError(f"Prepared product changed: {name}")
        return info

    np.save(work / "covariance.npy", build_tree_covariance(args.tree, samples).K)
    info = locus_calls.build(args, samples, sources, work)
    info.update(locus_models.index_patterns(work, args.out, samples, args.min_maf))
    products = [*work.glob("*.npy"), work / "complete.fa",
                *(args.out / (name+".tsv.gz") for name in ("calls", "loci", "contigs", "patterns"))]
    info["products"] = {str(p.relative_to(args.out)): digest(p) for p in products}
    info["prepared_bytes"] = sum(p.stat().st_size for p in products)
    atomic_json(ready, info)
    return info


def run(args, samples, sources, work):
    start = time.monotonic()
    expected = identity(args, sources)
    manifest = args.out / "loci_identity.json"
    if manifest.exists():
        if not args.resume or expected != json.loads(manifest.read_text()):
            raise ValueError("Existing locus run requires --resume and identical inputs, code and settings")
    else:
        atomic_json(manifest, expected)
    print(f"[loci] preparing calls for {len(samples)} samples", flush=True)
    info = prepare(args, samples, sources, work)
    prepared = time.monotonic()
    print(f"[loci] {info['loci']:,} loci, {info['patterns']:,} retained patterns, "
          f"{info['missing_calls']:,} missing calls", flush=True)
    if args.prepare_only:
        return 0
    possible = math.comb(info["patterns"], 2)
    if not possible:
        raise ValueError("Fewer than two variable locus patterns pass filtering")
    family = args.bonferroni_tests if args.bonferroni_tests is not None else possible
    if family < possible:
        raise ValueError("Cannot shrink the locus hypothesis family")
    complete = locus_models.scan_complete(args, work, family, info["complete_patterns"])
    full_done = time.monotonic()
    with closing(connect(work / "loci.sqlite")) as db:
        db.executescript("""
        CREATE TABLE IF NOT EXISTS scanned(v INTEGER,start INTEGER,n INTEGER,eligible INTEGER,
                                          PRIMARY KEY(v,start)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS partial_hits(u INTEGER,v INTEGER,p REAL,PRIMARY KEY(v,u)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS failures(u INTEGER,v INTEGER,status TEXT,PRIMARY KEY(v,u)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS effects(u INTEGER,v INTEGER,beta REAL,status TEXT,method TEXT,
                                          PRIMARY KEY(v,u)) WITHOUT ROWID;
        """)
        initargs = (work, args.tree, samples, args.null_backend == "tree", args.effect_backend == "tree")
        with process_pool(args.threads, locus_models.initialize, initargs) as pool:
            print("[loci] checking pairs with incomplete calls", flush=True)
            locus_models.scan_partial(db, pool, args, work, args.alpha/family)
            tested, eligible = db.execute("SELECT coalesce(sum(n),0),coalesce(sum(eligible),0) FROM scanned").fetchone()
            if tested != possible-math.comb(info["complete_patterns"], 2):
                raise RuntimeError("Incomplete coverage of pairs with missing observations")
            failed = db.execute("SELECT count(*) FROM failures").fetchone()[0]
            write_gzip(args.out / "incomplete_failures.tsv.gz", ["predictor_pattern", "response_pattern", "status"],
                       db.execute("SELECT u,v,status FROM failures ORDER BY v,u"))
            partial_done = time.monotonic()
            print("[loci] measuring gaps and fitting eligible effects", flush=True)
            summary = locus_results.export(db, pool, args, work, samples)
    summary.update({k: v for k, v in info.items() if k != "products"})
    summary.update(samples=len(samples), bonferroni_tests=family, raw_p_threshold=args.alpha/family,
                   distal_bp=args.distal_bp, complete_search=args.search,
                   complete_heuristic=args.search == "hierarchy",
                   complete_decisions=complete.get("counts_by_final_decision", {}),
                   complete_unqueried=complete.get("unqueried_pairs", 0),
                   incomplete_pairs=tested, incomplete_eligible=eligible, incomplete_failed=failed,
                   seconds_this_invocation=dict(prepare=prepared-start, complete_search=full_done-prepared,
                                                incomplete_search=partial_done-full_done,
                                                distance_effects_export=time.monotonic()-partial_done),
                   limitation="Unobserved placements may conceal proximity. Display order is not physical evidence.")
    atomic_json(args.out / "loci_summary.json", summary)
    print(f"[loci] complete: {args.out}", flush=True)
    return 0


def main(argv=None):
    args = parser().parse_args(argv)
    if args.flank_bp < 1 or args.distal_bp < 0 or args.threads < 1 or args.min_cell_count < 0:
        raise ValueError("Invalid context, distance, thread or cell-count setting")
    if not (0 <= args.min_maf <= .5 and 0 < args.alpha < 1):
        raise ValueError("Invalid MAF or alpha")
    if args.memory_gb is not None and not (math.isfinite(args.memory_gb) and args.memory_gb >= .25):
        raise ValueError("Invalid memory setting")
    try:
        import ahocorasick
        import PIL
    except ImportError as exc:
        raise ValueError('Install the loci extra with pip install ".[loci]"') from exc
    if "tree" in (args.null_backend, args.effect_backend):
        from .tree_null import compiled_contrasts
        if compiled_contrasts is None:
            raise ValueError('Install the tree extra with pip install ".[loci,tree]"')

    sources = locus_calls.manifest(args.assemblies)
    samples = [name for name, _ in records(args.fasta)]
    if len(samples) < 4 or len(set(samples)) != len(samples) or set(samples) != set(sources):
        raise ValueError("Require at least four unique FASTA samples matching the manifest exactly")
    if args.display_sample and args.display_sample not in sources:
        raise ValueError("Unknown display sample")
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()) and not (args.resume and (args.out / "loci_identity.json").is_file()):
        raise ValueError("Use a new output or --resume a locus run")
    work = args.out / ".loci_work"
    work.mkdir(exist_ok=True)
    with closing(sqlite3.connect(work / "coordinator.sqlite", timeout=0)) as lock:
        lock.execute("BEGIN EXCLUSIVE")
        with threadpool_limits(limits=1):
            return run(args, samples, sources, work)


if __name__ == "__main__":
    raise SystemExit(main())
