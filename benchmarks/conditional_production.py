"""Compare full Tool 1 profile runs on matched synthetic DBG cleaner exports."""
import argparse
from contextlib import redirect_stdout
import csv
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from benchmarks.conditional import panel, results
from ko_variation.calculate import main as calculate


MODES = {"reference": ["--mode", "reference"],
         "dense": ["--search", "bounded", "--null-backend", "dense"],
         "tree": ["--mode", "production"]}
PLANTED = {"AB", "CD", "EF", "GH"}


def inputs(run, n, seed, null, *, flip=.23):
    """Add one retained site per polymorphic locus, including masked carriers."""
    graph, analysis = run/"graph", run/"analysis"
    graph.mkdir(parents=True)
    analysis.mkdir()
    tree = panel(graph, seed=seed, null=null, n=n, markers=False, flip=flip)
    data = json.loads((graph/"graph.json").read_text())

    def read(name):
        with (graph/name).open() as stream:
            rows = csv.reader(stream, delimiter="\t")
            next(rows)
            return {key: list(map(int, values)) for key, *values in rows}

    def write(name, header, rows):
        with (analysis/name).open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(header)
            writer.writerows(rows)

    alleles, masks = read("alleles.tsv"), read("allele_callable.tsv")
    calls, observed, sites, sources = [], [], [], []
    for locus in data["loci"]:
        aid, pid = locus+"1", "p"+locus
        if aid not in alleles:
            continue
        yes, total = sum(alleles[aid]), sum(masks[locus])
        calls.append([pid, *alleles[aid]])
        observed.append([pid, *masks[locus]])
        sites.append([locus, pid, 1, "retained", f"A:{yes} C:{total-yes}", "A"])
        sources.append([locus, pid, 1, "A", aid])
    write("patterns.tsv", ["id", *data["samples"]], calls)
    write("pattern_masks.tsv", ["id", *data["samples"]], observed)
    write("variants.tsv", "locus pattern column reason counts positive".split(), sites)
    write("pattern_sources.tsv", "locus pattern column positive positive_alleles".split(), sources)
    counts = dict(loci=len(data["loci"]), patterns=len(sites), retained_sites=len(sites))
    (analysis/"settings.json").write_text(json.dumps(dict(
        samples=data["samples"], maf=.05, min_call_rate=1., counts=counts)))
    return tree


def scan(run, tree, mode, threads):
    out = run/mode
    start = perf_counter()
    with redirect_stdout(io.StringIO()):
        calculate(["--input", str(run), "--tree", str(tree), "--out", str(out),
                   "--threads", str(threads), *MODES[mode]])
    elapsed = perf_counter()-start
    summary = json.loads((out/"conditional_summary.json").read_text())
    settings = json.loads((out/"conditional_identity.json").read_text())["settings"]
    expected = "tree" if mode == "tree" else "dense"
    if settings["null_backend"] != expected or settings["features"] != "profiles":
        raise AssertionError(f"Unexpected backend or feature selection for {mode}")
    rows = results(out)
    if summary.get("failed_labels") or summary.get("failed_effect_labels"):
        raise AssertionError(f"Failed fits in {mode}")
    print(f"  {mode:9} {elapsed:.3f}s  labels={len(rows)}  nulls={summary.get('null_fits',0)}"
          f"  effects={summary.get('effect_fits',0)}  fallbacks={summary.get('tree_fallbacks',0)}"
          f"  dense builds/hits for refits and fallback="
          f"{summary.get('dense_subset_builds',0)}/{summary.get('dense_subset_hits',0)}", flush=True)
    return summary, rows


def compare(reference, candidate):
    first, a = reference
    second, b = candidate
    for key in ("bonferroni_tests", "threshold", "retained_by_kind", "eligible_labels", "distal"):
        if first.get(key, 0) != second.get(key, 0):
            raise AssertionError(f"{key} differs")
    numeric = ("p_score", "beta_score", "beta")
    delta = dict.fromkeys(numeric, 0.)
    for left, right in zip(a, b, strict=True):
        for field, value in left.items():
            other = right[field]
            if field in numeric and value and other:
                difference = abs(float(value)-float(other))
                if not np.isfinite(difference) or (field == "beta" and
                        not np.isclose(float(value), float(other), rtol=1e-8, atol=1e-10)):
                    raise AssertionError(f"{field} differs for {left['test_id']}")
                delta[field] = max(delta[field], difference)
            elif value != other:
                raise AssertionError(f"{field} differs: {value} vs {other}")
    print("  matched labels, maximum absolute differences", delta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=320)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.samples < 80 or args.threads < 1 or args.seed < 0:
        parser.error("Require >=80 samples, positive threads and a nonnegative seed")
    print(f"Synthetic profiles: n={args.samples}, threads={args.threads}, seed={args.seed}")
    with TemporaryDirectory() as tmp:
        # Warm tree kernels outside the paired timing, with separate caches and DB.
        warm = Path(tmp)/"warm"
        print("Warm-up")
        scan(warm, inputs(warm, 192, 42, False), "tree", 1)
        for null in (False, True):
            name = "null" if null else "planted"
            run = Path(tmp)/name
            tree = inputs(run, args.samples, args.seed+int(null), null)
            print(name)
            runs = {m: scan(run, tree, m, args.threads) for m in MODES}
            for mode in ("dense", "tree"):
                compare(runs["reference"], runs[mode])
            hits = {"".join(sorted((r["response_locus"], r["predictor_locus"])))
                    for r in runs["tree"][1] if r["effect_status"] == "OK"}
            expected = set() if null else PLANTED
            print("  detected planted", sorted(hits & expected), "other locus pairs", sorted(hits-expected))


if __name__ == "__main__":
    main()
