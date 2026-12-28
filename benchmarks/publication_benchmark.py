"""Synthetic Tool 2 benchmark. Run from the checkout with python -m benchmarks.publication_benchmark."""
import argparse
import csv
import gzip
import math
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time

import numpy as np
import psutil
import scipy
from scipy.stats import binomtest

from ko_variation import __version__, locus_index, visualise
from ko_variation.dataset import OCCURRENCE, SCHEMA, read_json
from ko_variation.discovery_store import atomic_json, digest, write_gzip


N = 256
ROOT = Path(__file__).resolve().parents[1]


def dataset(root, calls):
    """A star tree and complete synthetic positions, all beyond the distance cutoff."""
    folder = root / "data"
    folder.mkdir()
    width, n = calls.shape
    names = [f"s{i}" for i in range(n)]
    (root / "tree").write_text("(" + ",".join(f"{s}:1" for s in names) + ");")
    np.packbits(calls == 1, axis=1).tofile(folder / "presence.bin")
    np.packbits(calls < 0, axis=1).tofile(folder / "missing.bin")
    np.save(folder / "circles.npy", [0, 0])
    np.save(folder / "lengths.npy", np.full(width, 10))
    write_gzip(folder / "samples.tsv.gz", ["sample", "unchecked"], ((s, 0) for s in names))
    write_gzip(folder / "genomic_order.tsv.gz", ["rank", "locus"], enumerate(range(width)))
    u, s = np.nonzero(calls == 1)
    hits = np.zeros(len(u), dtype=OCCURRENCE)
    hits["locus"], hits["sample"], hits["contig"], hits["start"] = u, s, 1, 20000*u
    hits.tofile(folder / "occurrences.bin")
    locus_index.build(folder, calls.shape)
    atomic_json(folder / "manifest.json", dict(schema=SCHEMA, samples=names, loci=width,
                products={f.name: digest(f) for f in folder.iterdir()}))


def records(path):
    with gzip.open(path, "rt", encoding="utf8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def run(root, mode, width, options=None):
    out = root / mode
    cmd = [sys.executable, "-m", "ko_variation.calculate", *(options or ["--mode", mode]), "--threads", "1",
           "--input", root / "data", "--tree", root / "tree", "--out", out]
    peak = 0
    start = time.perf_counter()
    with psutil.Popen(cmd, cwd=ROOT, stdout=subprocess.DEVNULL) as proc:
        while proc.poll() is None:
            try:
                rss = 0
                for p in [proc, *proc.children(recursive=True)]:
                    rss += p.memory_info().rss
                peak = max(peak, rss)
            except psutil.NoSuchProcess:
                pass
            time.sleep(.02)
        if proc.returncode:
            raise subprocess.CalledProcessError(proc.returncode, cmd)
    wall = time.perf_counter() - start
    stats = read_json(out / "calculation_summary.json")
    if stats["bonferroni_tests"] != math.comb(width, 2):
        raise ValueError("Unexpected hypothesis family")
    rows = {}
    for r in records(out / "associations.tsv.gz"):
        key = tuple(sorted((int(r["predictor_locus"]), int(r["response_locus"]))))
        if key in rows or r["distance_status"] != "DISTAL":
            raise ValueError(f"Duplicate or non-distal synthetic pair {key}")
        rows[key] = r
    if len(rows) != stats["distance_rows"]:
        raise ValueError("Inconsistent distance row count")
    return stats, rows, wall, peak / 2**20


def validity(seed, repeats):
    for mixed in (False, True):
        truth = {(0, 1), (2, 3)} if mixed else set()
        tp = fp = families = failures = 0
        for i in range(repeats):
            if i % 10 == 0:
                print(f"{'Mixed' if mixed else 'Null'} family {i+1}/{repeats}", flush=True)
            rng = np.random.default_rng([seed, int(mixed), i])
            x = rng.integers(2, size=(8, N), dtype=np.int8)
            if mixed:
                for u, flip in [(0, .30), (2, .65)]:
                    x[u+1] = x[u] ^ (rng.random(N) < flip)
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                dataset(root, x)
                stats, rows, _, _ = run(root, "production", len(x))
            tp += len(rows.keys() & truth)
            fp += len(rows.keys() - truth)
            families += bool(rows.keys() - truth)
            failures += stats["search_counts"].get("failed_pairs", 0)
        interval = binomtest(families, repeats).proportion_ci()
        positives = repeats * len(truth)
        yield ("mixed" if mixed else "global_null", 8, repeats, dict(
            true_pairs=positives, null_pairs=28*repeats-positives, true_positives=tp,
            false_positives=fp, score_failures=failures,
            sensitivity=tp/positives if positives else None, precision=tp/(tp+fp) if tp+fp else None,
            false_positive_rate=fp/(28*repeats-positives), families_with_fp=families,
            fwer=families/repeats, fwer_low95=interval.low, fwer_high95=interval.high))


def clustered(seed, groups):
    """Nested 32-pattern blocks. Each additional mask separates a new block."""
    rng = np.random.default_rng([seed, 2])
    x = rng.integers(2, size=(4, N), dtype=np.int8)
    blocks = np.repeat(x[:groups], 32, axis=0)
    for i in range(groups):
        block = blocks[i*32:i*32+32]
        block[np.arange(31), np.arange(31)] ^= 1
        block[:, -1-i] = -1
    targets = np.tile(x[0], (3, 1))
    for i, (y, flips) in enumerate(zip(targets, (72, 96, 184))):
        y[rng.choice(N, flips, replace=False)] ^= 1
        y[-5-i] = -1
    return np.vstack((blocks, targets))


def peaks(root, mode):
    view = root / (mode + "-view")
    visualise.main(["--input", str(root / "data"), "--results", str(root / mode),
                    "--out", str(view), "--bins", "4", "--detail-limit", "0"])
    return {(r["row"], r["column"], sign): tuple(sorted((int(r[sign+"_predictor"]), int(r[sign+"_response"]))))
            for r in records(view / "bins.tsv.gz") for sign in ("positive", "negative")
            if r[sign+"_peak_beta"] and int(r["row"]) <= int(r["column"])}


def compare(root, calls):
    dataset(root, calls)
    ref, a, tr, mr = run(root, "reference", len(calls))
    prod, b, tp, mp = run(root, "production", len(calls))
    left, right = peaks(root, "reference"), peaks(root, "production")
    fields = ("predictor_locus", "response_locus", "min_gap_bp", "measured", "unknown",
              "unchecked", "co_present", "missing_call_samples", "inferred_samples", "beta_status")
    common = sorted(a.keys() & b.keys())
    changed = sum(any(a[k][f] != b[k][f] for f in fields) for k in common)
    keys = [k for k in common if a[k]["beta_status"] == b[k]["beta_status"] == "OK"]
    x, y = (np.array([float(rows[k]["beta"]) for k in keys]) for rows in (a, b))
    approx = [i for i, k in enumerate(keys) if b[k]["beta_method"] == "NEIGHBOUR"]
    counts = prod["search_counts"]
    bins = left.keys() | right.keys()
    # A different winner can be a tie. Compare both winners on the reference scale.
    fitted = dict(zip(keys, x))
    gaps = [abs(fitted[left[k]] - fitted[right[k]]) for k in left.keys() & right.keys()
            if left[k] != right[k] and left[k] in fitted and right[k] in fitted]
    preserved = sum(left.get(k) == right.get(k) for k in bins)
    return dict(possible_pairs=prod["bonferroni_tests"], reference_seconds=tr, production_seconds=tp,
                speedup=tr/tp, reference_peak_rss_MiB=mr, production_peak_rss_MiB=mp,
                direct=counts.get("direct", 0), incremental=counts.get("incremental", 0),
                single_overlap_pairs=counts.get("single_overlap_pairs", 0),
                variance_checked=counts.get("variance_checked", 0),
                variance_rejected=counts.get("variance_rejected", 0),
                bounded_negative=counts.get("bounded_negative", 0), bounded_positive=counts.get("bounded_positive", 0),
                ineligible=counts["ineligible_pairs"], score_failures=counts.get("failed_pairs", 0),
                reference_hits=len(a), production_hits=len(b), missing=len(a.keys()-b.keys()),
                extra=len(b.keys()-a.keys()), changed_status_or_coverage=changed,
                reference_fit_failures=len(a)-ref["beta_status"].get("OK", 0),
                production_fit_failures=len(b)-prod["beta_status"].get("OK", 0),
                matched_fits=len(keys), approximated=len(approx),
                sign_agreement=np.mean(np.sign(x) == np.sign(y)) if keys else None,
                beta_mae=np.mean(abs(x-y)) if keys else None,
                approximate_only_mae=np.mean(abs(x[approx]-y[approx])) if approx else None,
                beta_pearson_r=np.corrcoef(x, y)[0, 1] if keys and np.ptp(x) and np.ptp(y) else None,
                signed_bins=len(bins), peak_preservation=preserved/len(bins) if bins else None,
                changed_peaks_compared=len(gaps), reference_ties_within_1e_8=sum(d <= 1e-8 for d in gaps),
                max_reference_peak_gap=max(gaps, default=None))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--seed", type=int, default=712)
    p.add_argument("--replicates", type=int, default=20)
    args = p.parse_args()
    if args.out.exists() or args.seed < 0 or args.replicates < 1:
        p.error("Choose a new output path, nonnegative seed and positive replicate count")
    rows = []
    for groups in (1, 2, 4):
        calls = clustered(args.seed, groups)
        with tempfile.TemporaryDirectory() as tmp:
            result = compare(Path(tmp), calls)
        print(f"{len(calls)} patterns, {result['missing']} missing, {result['extra']} extra, "
              f"{result['incremental']} incremental, {result['bounded_negative']} bounded negative", flush=True)
        rows.append(("clustered", len(calls), 1, result))
    for field in ("incremental", "bounded_negative", "approximated"):
        if not any(r[field] for _, _, _, r in rows):
            print(f"Warning: no coverage for {field}", file=sys.stderr)
    widths = np.log([width for _, width, _, _ in rows])
    slopes = {mode+"_log_time_slope": np.polyfit(widths, np.log([r[mode+"_seconds"] for _, _, _, r in rows]), 1)[0]
              for mode in ("reference", "production")}
    rows.append(("scaling", "35-131", 1, slopes))
    rows.extend(validity(args.seed, args.replicates))
    rows.append(("environment", "NA", "NA", dict(python=platform.python_version(), platform=platform.platform(),
                 numpy=np.__version__, scipy=scipy.__version__, psutil=psutil.__version__, workers=1)))
    with args.out.open("x", newline="", encoding="utf8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["kovar", "seed", "samples", "scenario", "patterns", "replicates", "metric", "value"])
        for scenario, width, reps, metrics in rows:
            for name, value in metrics.items():
                writer.writerow([__version__, args.seed, N, scenario, width, reps, name,
                                 "NA" if value is None else value])
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
