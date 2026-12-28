"""Paired binary and revision 1 calculations with planted signed associations."""
import argparse
from pathlib import Path
import tempfile

import numpy as np
from calculation_validation import calculate, read_json, table, write_panel, atomic_json


def trial(root, seed, width, n, reverse):
    rng = np.random.default_rng(seed)
    calls = rng.integers(0, 2, (width, n), dtype=np.int8)
    truth = {}
    for i in range(0, 8, 2):
        sign = 1 if i % 4 == 0 else -1
        truth[i, i+1] = sign
        calls[i+1] = calls[i] ^ (sign < 0)
        for state in (0, 1):
            calls[i+1, rng.choice(np.flatnonzero(calls[i] == state), n//7, replace=False)] ^= 1
    # Same assigned detections in both inputs. Only the uncertainty records differ.
    uncertain = calls.copy()
    for row in uncertain:
        row[rng.choice(np.flatnonzero(row == 0), 4, replace=False)] = -1
    results = {}
    for label, matrix in (("complete", calls), ("uncertain", uncertain)):
        folder = root/label
        data = write_panel(folder, matrix)
        modes = ["masked", "binary"]
        if reverse:
            modes.reverse()
        if label == "uncertain":
            modes.append("reference")
        for name in modes:
            out = folder/name
            calculate.main(["--input", str(data), "--tree", str(folder/"tree"), "--out", str(out),
                            "--mode", "reference" if name == "reference" else "production",
                            "--threads", "1"] + (["--masked-calls"] if name == "masked" else []))
            stats = read_json(out/"calculation_summary.json")
            hits = {}
            for r in table(out/"associations.tsv.gz"):
                key = tuple(sorted((int(r["predictor_locus"]), int(r["response_locus"]))))
                hits[key] = float(r["beta"]) if r["beta_status"] == "OK" else None
            counts = stats.get("search_counts", {})
            results[label+"_"+name] = dict(
                tests=stats["bonferroni_tests"], elapsed=stats["elapsed_seconds"],
                search=stats["seconds"]["search"], null_fits=counts.get("null_fits"),
                eligible=counts.get("eligible"), failures=counts.get("unscored_failures"),
                recovered=len(truth.keys() & hits.keys()), extra=len(hits.keys()-truth.keys()),
                correct_sign=sum((hits.get(k) or 0)*v > 0 for k,v in truth.items()),
                effects={f"{i},{j}":b for (i,j),b in hits.items()})
    return dict(seed=seed, runs=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seeds", type=int, nargs="+", default=[712, 713, 714])
    parser.add_argument("--width", type=int, default=32)
    parser.add_argument("--samples", type=int, default=192)
    args = parser.parse_args()
    if args.out.exists() or args.width < 8 or args.samples < 192:
        parser.error("Use a fresh report path, width >= 8 and samples >= 192")
    trials = []
    for i, seed in enumerate(args.seeds):
        with tempfile.TemporaryDirectory() as tmp:
            trials.append(trial(Path(tmp), seed, args.width, args.samples, i % 2))
    atomic_json(args.out, dict(samples=args.samples, width=args.width, trials=trials))
