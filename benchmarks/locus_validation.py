"""Compare full tree effects with dense refits on a synthetic, clustered binary panel."""
import argparse
from collections import Counter
import json
from pathlib import Path
import tempfile
import time

import numpy as np
from scipy.special import expit
from threadpoolctl import threadpool_limits

from ko_variation import glmm, kinship
from ko_variation.locus_models import Models
from ko_variation.locus_results import evidence


def distance_check(n, pairs, seed):
    """Compare batched gaps with a scalar scan over a synthetic circular coordinate system."""
    rng = np.random.default_rng(seed)
    circumference, cutoff = 1000000, 100
    shape = (2*pairs, n)
    x = rng.integers(0, 2, shape, dtype=np.int8)
    chrom = np.ones(shape, dtype=np.int32)
    start = rng.integers(0, circumference, shape)
    sizes = rng.integers(10, 100, shape[0])
    for i in range(pairs):
        u, v = 2*i, 2*i+1
        x[u:v+1, :2] = 1
        if i % 4 == 0:
            start[v, 0] = (start[u, 0]+sizes[u]+cutoff) % circumference
        elif i % 4 == 1:
            chrom[u, 0] = -2
            x[v, 1] = -1
        elif i % 4 == 2:
            chrom[u, :] = -1

    def scalar(u, v):
        both = measured = unknown = unchecked = missing = 0
        shortest = None
        for j in range(n):
            a, b = int(x[u,j]), int(x[v,j])
            missing += min(a,b) < 0
            if not a or not b:
                continue
            both += a == b == 1
            if -2 in (chrom[u,j], chrom[v,j]):
                unchecked += 1
            elif a < 0 or b < 0 or chrom[u,j] <= 0 or chrom[u,j] != chrom[v,j]:
                unknown += 1
            else:
                measured += 1
                delta = (start[u,j]-start[v,j]) % circumference
                gap = max(0, min(delta-sizes[v], circumference-delta-sizes[u]))
                shortest = gap if shortest is None else min(shortest, gap)
        state = ("UNRESOLVED" if shortest is None else "LOCAL" if shortest <= cutoff
                 else "PROVISIONALLY_DISTAL" if unknown+unchecked else "DISTAL")
        return state, shortest, both, measured, unknown, unchecked, missing

    u = np.arange(0, 2*pairs, 2)
    began = time.perf_counter()
    expected = [scalar(i, i+1) for i in u]
    split = time.perf_counter()
    observed = list(evidence(x, chrom, start, sizes, np.array([0, circumference]), u, u+1, cutoff))
    ended = time.perf_counter()
    if observed != expected:
        raise AssertionError("Distance or coverage discrepancy")
    return dict(pairs=pairs, scalar_seconds=split-began, batch_seconds=ended-split,
                input_bytes=sum(arr.nbytes for arr in (x, chrom, start, sizes)),
                matched_by_class=dict(Counter(row[0] for row in observed)))


def benchmark(folder, n, pairs, seed):
    rng = np.random.default_rng(seed)
    names = [f"s{i}" for i in range(n)]
    tree = folder / "tree.nwk"
    groups = np.array_split(np.arange(n), 8)
    tree.write_text("("+",".join("("+",".join(f"s{i}:0.3" for i in g)+"):1.5" for g in groups)+");")
    K = kinship.build_tree_covariance(tree, names).K
    calls = np.zeros((pairs*2,n), dtype=np.int8)
    effects = np.resize([0., 1., -1., 2., -2., .5], pairs)
    noise = np.repeat(np.arange(len(groups)), list(map(len, groups)))
    for i, beta in enumerate(effects):
        x, y = calls[2*i:2*i+2]
        x[:] = rng.binomial(1, .45, n)
        y[:] = rng.binomial(1, expit(beta*(x-.5)+rng.normal(size=8)[noise]))
        if i % 2:
            x[::13] = -1
    for key, value in dict(covariance=K, calls=calls, complete=(calls >= 0).all(1),
                           representatives=np.arange(len(calls))).items():
        np.save(folder / key, value)
    dense = Models(folder)
    fast = Models(folder, tree, names, tree_effects=True)
    started = time.perf_counter()
    for engine in (dense, fast):
        engine.effect((0, 1))
        engine.effect((2, 3))
    warmup = time.perf_counter() - started
    durations = {"dense": [], "tree": []}
    status = Counter()
    decisions = Counter()
    errors = []
    signs = 0
    raw_threshold = .05 / pairs
    for i, beta in enumerate(effects):
        u, v = 2*i, 2*i+1
        x, y = calls[u:v+1]
        keep = (x >= 0) & (y >= 0)
        reference, cache = glmm.fit_null_glmm(v, y[keep], K[np.ix_(keep,keep)])
        if reference.status == "OK":
            result, = glmm.score_predictor_block(x[keep], cache, compute_spa_adjustment=False)
            if result.status == "OK":
                decisions["signal" if beta else "null"] += 1
                if result.p_score <= raw_threshold:
                    decisions["detected_signal" if beta else "detected_null"] += 1
        methods = [("dense", dense), ("tree", fast)]
        rng.shuffle(methods)
        results = {}
        for name, engine in methods:
            started = time.perf_counter()
            _, _, value, fit_status, method = engine.effect((u, v))
            durations[name].append(time.perf_counter()-started)
            status[f"{name}/{method}/{fit_status}"] += 1
            results[name] = value
        if None not in results.values():
            errors.append(abs(results["dense"] - results["tree"]))
            signs += int(np.sign(results["dense"]) != np.sign(results["tree"]))
    del dense, fast
    return dict(samples=n, pairs=pairs, seed=seed, warmup_seconds=warmup,
                median_seconds={k:float(np.median(v)) for k,v in durations.items()},
                status=dict(status), compared=len(errors), sign_disagreements=signs,
                max_abs_beta_difference=max(errors, default=None),
                synthetic_score_decisions=dict(decisions), reference_threshold=raw_threshold)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=256)
    parser.add_argument("--pairs", type=int, default=24)
    parser.add_argument("--seed", type=int, default=811)
    args = parser.parse_args()
    if args.samples < 32 or args.pairs < 2:
        parser.error("Use at least 32 samples and two pairs")
    with tempfile.TemporaryDirectory() as tmp, threadpool_limits(limits=1):
        result = benchmark(Path(tmp), args.samples, args.pairs, args.seed)
        result["distance"] = distance_check(args.samples, 512, args.seed)
        print(json.dumps(result, indent=2))
