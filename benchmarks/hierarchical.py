"""Paired synthetic variant-pair benchmark. No production inputs or checkpoints."""
import argparse
from collections import Counter
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from scipy.special import expit
from threadpoolctl import threadpool_limits

from ko_variation import cleaner, glmm, tree_null
from ko_variation.conditional import ConditionalNulls, build_tree_covariance


METHODS = ("dense", "tree", "hierarchical")
# Each replicate is a prespecified family of four independent locus pairs.
# Effects on response allele log odds: parent carriage, then target vs alternative.
CASES = (("null", 0., 0.), ("carriage_only", 1.6, 0.),
         ("positive", 0., 1.4), ("opposing", 1.6, -1.4))
CUTOFF = .05 / len(CASES)


def bits(a):
    return int.from_bytes(np.packbits(a, bitorder="little"), "little")


def simulate(rng, L, gamma, beta):
    """Co-carried genes, independent phylogenetic effects and 2% missing calls."""
    n = len(L)

    def draw(eta):
        return rng.random(n) < expit(eta + .8 * (L @ rng.normal(size=n)))

    a = draw(.9)
    b = draw(-.3 + 1.8*a)
    x = a & draw(0.)
    y = b & draw(gamma*(a-.5) + beta*(x-.5*a))
    mx = a & (rng.random(n) >= .02)
    my = b & (rng.random(n) >= .02)
    joint = mx & my
    cells = np.bincount(2*y[joint] + x[joint], minlength=4)
    eligible = (cleaner.retained(bits(x & mx), bits(mx), .05)
                and cleaner.retained(bits(y & my), bits(my), .05) and min(cells) >= 20)
    # Absent A is observed. Only unresolved carriers of A need exclusion.
    return bool(eligible), a, x, y, joint, my & (~a | mx)


def evaluate(method, nulls, data):
    eligible, a, x, y, joint, expanded = data
    adjusted = method == "hierarchical"
    mask = bits(expanded if adjusted else joint)
    result = dict(n=mask.bit_count(), status="ineligible", scan_s=0., refit_s=0.,
                  fallback=0, p=None, hit=None, estimate=None)
    if not eligible:
        return result
    start = perf_counter()
    nuisance = None
    if adjusted:
        (idx, sub, eigen, _), _ = nulls.subsets.get(mask, lambda: nulls.subset(mask))
        response = y[idx]
        if not a[idx].all():
            nuisance = a[idx, None]
        fit, cache = glmm.fit_logistic_mixed(response, sub, covariates=nuisance,
                                             kinship_eigensystem=eigen)
    else:
        stats = Counter()
        idx, response, fit, cache = nulls.get(0, mask, bits(y & joint), stats)
        result["fallback"] = stats["tree_fallbacks"]
    predictor = x[idx, None]
    result["status"] = "null_" + fit.status
    if fit.converged:
        score, = glmm.score_predictor_block(predictor, cache, compute_spa_adjustment=False)
        result["status"] = "score_" + score.status
        if score.status == "OK":
            result.update(p=float(score.p_score), hit=int(score.p_score <= CUTOFF))
    result["scan_s"] = perf_counter()-start
    if result["p"] is None:
        return result

    # Refit even nonsignificant pairs to measure recovery without winner selection.
    start = perf_counter()
    if not adjusted:
        sub, eigen = nulls.effect_inputs(mask)
    design = predictor if nuisance is None else np.column_stack((nuisance, predictor))
    effect, _ = glmm.fit_logistic_mixed(response, sub, covariates=design, kinship_eigensystem=eigen)
    result["refit_s"] = perf_counter()-start
    result["status"] = "OK" if effect.converged else "effect_" + effect.status
    if effect.converged:
        result["estimate"] = float(effect.beta[-1])
    return result


def report(rows):
    print(f"Bonferroni p <= {CUTOFF:g} per four-pair panel. Times are single-worker totals.")
    for method in METHODS:
        tests = [r for r in rows if r["method"] == method and r["status"] != "ineligible"]
        valid = [r for r in tests if r["hit"] is not None]
        null = [r for r in valid if not r["beta"]]
        signal = [r for r in valid if r["beta"]]
        errors = [abs(r["estimate"]-r["beta"]) for r in signal if r["estimate"] is not None]
        mae = f"{np.mean(errors):.3f}" if errors else "NA"
        print(f"{method:12} eligible {len(tests)}/{len(rows)//3}  "
              f"scan {sum(r['scan_s'] for r in tests):.3f}s  "
              f"refits {sum(r['refit_s'] for r in tests):.3f}s  "
              f"FP {sum(r['hit'] for r in null)}/{len(null)}  "
              f"TP {sum(r['hit'] for r in signal)}/{len(signal)}  "
              f"signal beta MAE {mae}  failures {sum(r['status'] != 'OK' for r in tests)}  "
              f"fallbacks {sum(r['fallback'] for r in tests)}")
    baseline = {(r["panel"], r["case"]): r for r in rows if r["method"] == "dense"}
    for method in METHODS[1:]:
        paired = [(r, baseline[r["panel"], r["case"]]) for r in rows if r["method"] == method]
        scored = [(r, b) for r, b in paired if None not in (r["p"], b["p"])]
        changes = sum(r["hit"] != b["hit"] for r, b in scored)
        delta = max((abs(r["p"]-b["p"]) for r, b in scored), default=float("nan"))
        print(f"{method} vs dense: {changes}/{len(scored)} changed decisions, max |delta p| {delta:.3g}")


def run(args, path):
    rng = np.random.default_rng(args.seed)
    samples = [f"s{i}" for i in range(args.samples)]
    clades = ["(" + ",".join(s+":0.35" for s in samples[j::12]) + "):0.65" for j in range(12)]
    path.write_text("(" + ",".join(clades) + ");", encoding="ascii")
    K = build_tree_covariance(path, samples).K
    L = np.linalg.cholesky(K)
    engines = {m: ConditionalNulls(None if m == "tree" else K, samples, path if m == "tree" else None, True)
               for m in METHODS}
    # Compile the same tree kernels before timing without touching the scan caches or RNG.
    warm = np.arange(args.samples)
    all_tips = np.ones(args.samples, dtype=bool)
    evaluate("tree", ConditionalNulls(None, samples, path, True),
             (True, all_tips, warm % 2 == 0, warm % 4 < 2, all_tips, all_tips))
    rows = []
    for panel in range(args.panels):
        for case, gamma, beta in CASES:
            data = simulate(rng, L, gamma, beta)
            for m in rng.permutation(METHODS):
                rows.append(dict(panel=panel, case=case, method=str(m), gamma=gamma, beta=beta,
                                 **evaluate(m, engines[m], data)))
        print(f"Completed panel {panel+1}/{args.panels}", flush=True)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", type=int, default=384)
    p.add_argument("--panels", type=int, default=8)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--out", type=Path, help="Optional new per-pair TSV")
    args = p.parse_args()
    if args.samples < 80 or args.panels < 1 or args.seed < 0:
        p.error("Require at least 80 samples, one panel and a nonnegative seed")
    if args.out and args.out.exists():
        p.error("Choose a new --out file")
    if tree_null.numba is None:
        p.error("Install tree support with python -m pip install -e .")
    print(f"Synthetic benchmark: n={args.samples}, panels={args.panels}, seed={args.seed}", flush=True)
    with TemporaryDirectory() as tmp, threadpool_limits(limits=1):
        rows = run(args, Path(tmp)/"synthetic.nwk")
    if args.out:
        with args.out.open("x", encoding="utf8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    report(rows)


if __name__ == "__main__":
    main()
