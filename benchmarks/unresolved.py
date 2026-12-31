"""Read-only sensitivity to forcing unresolved carriers to state 1 or 2."""
import argparse
from collections import Counter
from itertools import combinations
from math import log
from pathlib import Path
from random import Random

import numpy as np
from threadpoolctl import threadpool_limits

from ko_variation import cleaner, glmm, profiles
from ko_variation.conditional import ConditionalNulls, build_tree_covariance, family_size


def design(variants):
    # Each entry is (observed mask, positive calls). Keep response order fixed.
    (my, y), (mx, x) = variants
    m = my & mx
    return m, y & m, x & m


def log_odds(design):
    m, y, x = design
    a, b, c, d = [(u & v).bit_count() for u in (y, m ^ y) for v in (x, m ^ x)]
    return log(a*d/(b*c)) if min(a, b, c, d) >= 20 else None


def adjusted(nulls, design):
    mask, ybits, xbits = design
    idx, y, fit, cache = nulls.get(0, mask, ybits, Counter())
    if not fit.converged:
        return None
    x = nulls.vector(xbits)[idx, None]
    score, = glmm.score_predictor_block(x, cache, compute_spa_adjustment=False)
    sub, eigen = nulls.effect_inputs(mask)
    model, _ = glmm.fit_logistic_mixed(y, sub, covariates=x, kinship_eigensystem=eigen)
    if score.status == "OK" and model.converged:
        return float(model.beta[-1]), score.p_score


def compare(pairs, labels, nulls, limit, cutoff):
    for mode in (1, 2):
        stats, raw, beta = Counter(), [], []
        for i, j in pairs:
            a, b = labels[i], labels[j]
            if a[0] == b[0]:
                continue
            stats["cross_locus"] += 1
            old, new = [design((a[k], b[k])) for k in (1, mode+1)]
            if old == new:
                continue
            stats["changed"] += 1
            before, after = log_odds(old), log_odds(new)
            if before is None or after is None:
                if before is None and after is None:
                    stats["both_ineligible"] += 1
                else:
                    stats["gained" if before is None else "lost"] += 1
                continue
            raw.append(abs(after-before))
            if nulls is not None and stats["attempted"] < limit:
                stats["attempted"] += 1
                u, v = adjusted(nulls, old), adjusted(nulls, new)
                if u is None or v is None:
                    stats["fit_failures"] += 1
                    continue
                beta.append(abs(v[0]-u[0]))
                stats["score_flips"] += int((u[1] <= cutoff) != (v[1] <= cutoff))
        print(f"Force {mode}: {stats['changed']} changed designs,", dict(stats))
        for name, values in (("raw log OR", raw), ("adjusted beta", beta)):
            if values:
                print(f"  |change in {name}| n={len(values)}, median/p95/max",
                      np.round(np.percentile(values, [50, 95, 100]), 5))


def synthetic():
    """Known null and planted associations, 12 unresolved among 600 carriers."""
    rng = np.random.default_rng(42)
    # Rows: target, alternative, absent. Columns: B present, B absent.
    # The 600 noncarriers have the same B frequency as the carriers.
    for target in (30, 60):
        true = np.array([[target, 30], [300-target, 270], [300, 300]])
        def measures(t):
            cells = np.stack((t[:, :2], np.stack((t[:, :2].sum(1), t[:, 2]), axis=1)), axis=1)
            odds = cells[..., 0, 0]*cells[..., 1, 1]/(cells[..., 0, 1]*cells[..., 1, 0])
            return np.log(odds), cells.min(axis=(2, 3)) >= 20

        truth, _ = measures(true[None])
        print("True log OR [variant vs B, carriage vs B]", truth[0].round(4))
        random = rng.multivariate_hypergeometric(true[:2].ravel(), 12, size=10000).reshape(-1, 2, 2)
        for name, missing in (("random", random), ("alternative B+", np.array([[[0, 0], [12, 0]]])),
                              ("target B+", np.array([[[12, 0], [0, 0]]]))):
            calls = np.tile(true, (len(missing), 1, 1))
            calls[:, :2] -= missing
            masked, ok = measures(calls)
            # Masking changes only the allele test. Carriage is observed.
            for state, row in ((1, 0), (2, 2)):
                forced = calls.copy()
                forced[:, row] += missing.sum(1)
                values, eligible = measures(forced)
                k = state-1
                keep = eligible[:, k]
                error = abs(values[keep, k]-truth[0, k])
                print(name, "force", state, "variant" if state == 1 else "carriage", "mean |log OR error|",
                      round(error.mean(), 4) if len(error) else "ineligible",
                      "eligible", int(keep.sum()), "/", len(keep))
            error = abs(masked[ok[:, 0], 0]-truth[0, 0])
            print(name, "mask variant mean |log OR error|",
                  round(error.mean(), 4) if len(error) else "ineligible")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, nargs="?", help="DBG cleaner run or graph folder, omit for synthetic")
    parser.add_argument("--pairs", type=int, default=50000)
    parser.add_argument("--tree", type=Path, help="Also run paired dense GLMM fits")
    parser.add_argument("--fits", type=int, default=20, help="Max changed, jointly eligible pairs per scenario")
    args = parser.parse_args()
    if args.run is None:
        if args.tree:
            parser.error("--tree requires a DBG cleaner run")
        return synthetic()
    folder = cleaner.graph_folder(args.run)
    if not folder or args.pairs < 1 or args.fits < 0:
        parser.error("Check run directory, --pairs and --fits")
    graph = cleaner.read_json(folder/"graph.json")
    samples, groups, spans = cleaner.load(folder, .05, graph, analysis=profiles.select(folder, "profiles"))
    del spans
    carriage = cleaner.matrix(folder, "carriage", samples, graph["loci"])
    resolved = cleaner.matrix(folder, "allele_callable", samples, graph["loci"])
    del graph
    unknown = {k: c & ~resolved[k] for k, c in carriage.items()}
    print(len(samples), "isolates,", len(carriage), "loci, unresolved carrier calls",
          sum(u.bit_count() for u in unknown.values()), "/", sum(c.bit_count() for c in carriage.values()),
          "across", sum(bool(u) for u in unknown.values()), "loci")
    labels, counts = [], Counter()
    variant_masks, carrier_masks = set(), set()
    for pattern, features in groups:
        base = pattern.mask, pattern.bits
        for f in features:
            c = carriage[f.locus]
            if pattern.variant:
                variant_masks.add(pattern.mask)
                carrier_masks.add(c)
            # 1 is a per-target stress test. Never assign all profiles in a real genome.
            one = (c, pattern.bits | (c & ~pattern.mask)) if pattern.variant else base
            # 2 removes unresolved locus carriage. Site-only gaps don't erase a known gene.
            two = base if pattern.variant else (pattern.mask, c & ~unknown[f.locus])
            labels.append((f.locus, base, one, two))
            counts[f.kind] += 1
            counts[f.kind+"_affected"] += int(base != one or base != two)
    print("Retained labels", dict(counts))
    print("Distinct variant masks now / with complete carrier calls", len(variant_masks), "/", len(carrier_masks))
    n, rng = len(labels), Random(42)
    if n*(n-1)//2 <= args.pairs:
        pairs = [(j, i) for i, j in combinations(range(n), 2)]
        rng.shuffle(pairs)
    else:
        pairs = [sorted(rng.sample(range(n), 2), reverse=True) for _ in range(args.pairs)]
    nulls = None
    if args.tree:
        tree = build_tree_covariance(args.tree, samples)
        if tree.details["n_tree_tips"] != len(samples):
            parser.error("Tree tips must match samples")
        nulls = ConditionalNulls(tree.K, samples, None, True)
    compare(pairs, labels, nulls, args.fits, .05/max(1, family_size(groups)))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
