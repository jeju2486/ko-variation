"""Compare bounded workers against a saved baseline module on matched binary data."""
import argparse
import importlib.util
import math
from pathlib import Path
import platform
import tempfile
from time import perf_counter

import numpy as np
import scipy
from scipy.special import chdtri
from threadpoolctl import threadpool_limits

from ko_variation import bounded_loci, glmm, locus_models
from ko_variation.discovery_store import atomic_json, digest


FLIPS = (.15, .21, .32, .38, .62, .68, .79, .85)
THRESHOLD = .05 / math.comb(257000, 2)


def panel(work, seed, n, width, groups, noise):
    """One selected response, eight planted links and independent background draws."""
    rng = np.random.default_rng(seed)
    group = np.arange(n)*groups//n
    K = .9*(group[:, None] == group) + .1*np.eye(n)
    calls = rng.integers(2, size=(width+1, n), dtype=np.int8)
    ancestor = np.arange(groups) % 2
    rng.shuffle(ancestor)
    calls[-1] = ancestor[group] ^ (rng.random(n) < noise)
    for i, flip in enumerate(FLIPS):
        calls[i] = calls[-1] ^ (rng.random(n) < flip)
    np.save(work/"covariance.npy", K)
    np.save(work/"calls.npy", calls)
    np.packbits(calls, axis=1).tofile(work/"presence.bin")
    locus_models.index_patterns(work, work, [], .05, write_fasta=False)
    bounded_loci.prepare(work, work, minimum=20, binary=True)
    if len(np.load(work/"active.npy")) != len(calls):
        raise ValueError("Inactive or duplicate pattern in panel")
    return width, width, 20, (THRESHOLD, chdtri(1, THRESHOLD))


def direct(work, v):
    """Independent four-cell check and full scoring, excluded from timings."""
    models = locus_models.Models(work)
    y = models.calls[v]
    fit, cache = models.null(v, np.ones(len(y), bool).tobytes())
    if not fit.converged or fit.status != "OK":
        raise ValueError(fit.status)
    eligible, hits = 0, []
    for start in range(0, v, 128):
        X = models.calls[start:min(start+128, v)]
        ids = np.flatnonzero(np.minimum.reduce([((X == i) & (y == j)).sum(1)
                                               for i in (0, 1) for j in (0, 1)]) >= 20)
        eligible += len(ids)
        if len(ids):
            results = glmm.score_predictor_block(X[ids].T, cache, compute_spa_adjustment=False)
            for i, result in zip(ids, results):
                if result.status != "OK":
                    raise ValueError(result.status)
                if result.p_score <= THRESHOLD:
                    hits.append(int(start+i))
    return eligible, hits


def trial(work, arms, job, repeats):
    expected, runs = None, []
    for repeat in range(repeats):
        for name, module in (arms if repeat % 2 == 0 else reversed(arms)):
            start = perf_counter()
            model = locus_models.Models(work)
            _, stats, hits, errors = module.evaluate(model, job)
            elapsed = perf_counter() - start
            del model
            result = stats["visited"], stats["eligible"], sorted(hits), sorted(errors)
            if expected is None:
                expected = result
            if result != expected or errors:
                raise ValueError("Changed pair coverage, hit records or scoring failures")
            runs.append(dict(name=name, wall=elapsed, **module.profile(stats)))
            print(name, round(elapsed, 3), "seconds,", stats["direct"], "direct,", len(hits), "hits",
                  flush=True)
    eligible, ids = direct(work, job[0])
    if eligible != expected[1] or ids != [row[0] for row in expected[2]]:
        raise ValueError("Mismatch against exhaustive scoring")
    return dict(eligible=eligible, hits=ids, planted_hits=sum(i < len(FLIPS) for i in ids), runs=runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True, help="Trusted earlier bounded_loci.py")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--samples", type=int, default=768)
    parser.add_argument("--width", type=int, default=32768)
    parser.add_argument("--seeds", nargs="+", type=int, default=[712, 713])
    parser.add_argument("--repeats", type=int, default=2)
    args = parser.parse_args()
    if (args.out.exists() or args.samples < 256 or args.width < len(FLIPS) or
            args.width >= 257000 or args.repeats < 1):
        parser.error("Use a fresh output, at least 256 samples, 8-256999 predictors and positive repeats")
    spec = importlib.util.spec_from_file_location("ko_variation.baseline", args.baseline)
    baseline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(baseline)
    arms = [("baseline", baseline), ("progressive", bounded_loci)]
    report = dict(samples=args.samples, predictors=args.width, threshold=THRESHOLD, flips=FLIPS,
                  baseline=digest(args.baseline), progressive=digest(Path(bounded_loci.__file__)),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  platform=platform.system(), panels=[])
    with threadpool_limits(limits=1):
        for seed in args.seeds:
            for groups, noise in [(2, .15), (16, .2), (16, .5)]:
                print("seed", seed, "groups", groups, "noise", noise, flush=True)
                with tempfile.TemporaryDirectory() as tmp:
                    work = Path(tmp)
                    job = panel(work, seed, args.samples, args.width, groups, noise)
                    result = trial(work, arms, job, args.repeats)
                report["panels"].append(dict(seed=seed, groups=groups, noise=noise, **result))
                atomic_json(args.out, report)
                arms.reverse()


if __name__ == "__main__":
    main()
