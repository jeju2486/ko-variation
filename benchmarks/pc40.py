"""Compare Tool 2 search strategies on matched structured binary panels."""
import argparse
import math
from pathlib import Path
import platform
import tempfile

import numpy as np
import scipy

from .publication_benchmark import dataset, run
from ko_variation.discovery_store import atomic_json


def panel(root, seed, noise, lineage):
    """One group larger than a leaf, three smaller groups and independent loci."""
    rng = np.random.default_rng(seed)
    n = 192

    def descendant(ancestor, changes):
        row = ancestor.copy()
        row[rng.choice(n, changes, replace=False)] ^= 1
        return row

    rows, truth = [], {}
    for size, flips, sign in [(36, 52, 1), (8, 56, -1), (8, 64, 1), (8, 66, -1)]:
        if lineage:
            ancestor = rng.integers(2, size=n//4, dtype=np.int8).repeat(4)
            anchor = descendant(ancestor, flips//2)
        else:
            anchor = rng.integers(2, size=n, dtype=np.int8)
        block = np.tile(anchor, (size, 1))
        # Each member differs at 1-8 positions, all within the top-level group.
        for i in range(1, size):
            block[i] = descendant(anchor, 1 + i % 8)
            while (block[:i] == block[i]).all(axis=1).any():
                block[i] = descendant(anchor, 1 + i % 8)
        target = descendant(ancestor, flips//2) if lineage else descendant(anchor, flips)
        target ^= sign < 0
        j = len(rows) + size
        truth.update({(i, j): sign for i in range(len(rows), j)})
        rows.extend(block)
        rows.append(target)
    if lineage:
        for _ in range(noise):
            rows.append(descendant(rng.integers(2, size=n//4, dtype=np.int8).repeat(4), 30))
    else:
        rows.extend(rng.integers(2, size=(noise, n), dtype=np.int8))
    calls = np.asarray(rows)
    if len(np.unique(calls, axis=0)) != len(calls):
        raise ValueError("Duplicate synthetic pattern. Choose another seed.")
    dataset(root, calls)
    # Distinct internal branch lengths avoid the tied PC spectrum of a star tree.
    clades = ["(" + ",".join(f"s{i}:1" for i in range(j, j+4)) + f"):{.12+j/800:.4f}"
              for j in range(0, n, 4)]
    (root/"tree").write_text("(" + ",".join(clades) + ");")
    eligible = sum(int(np.bincount(2*calls[i] + calls[j], minlength=4).min() >= 20)
                   for i, j in truth)
    return len(calls), truth, eligible


def trial(root, seed, noise, fractions, rotation, lineage):
    width, truth, eligible = panel(root, seed, noise, lineage)
    arms = {"exhaustive": ["--search", "exhaustive"], "bounded": ["--search", "bounded"],
            "hierarchy": ["--search", "hierarchy", "--coarse-screen", "none"]}
    for f in fractions:
        arms[f"pc40_{f}"] = ["--search", "hierarchy", "--coarse-screen", "pc", "--coarse-retain", str(f)]
    order = list(arms)
    start = rotation % len(order)
    results, hits = {}, {}
    for name in order[start:] + order[:start]:
        stats, rows, wall, rss = run(root, name, width, arms[name])
        if stats["raw_p_threshold"] != .05/math.comb(width, 2):
            raise ValueError("Unexpected significance threshold")
        hits[name] = set(rows)
        screen = stats.get("coarse_screen")
        if name.startswith("pc40"):
            if not screen or screen["effective_pcs"] != 40 or screen["retained_fraction"] != float(arms[name][-1]):
                raise ValueError("Unexpected PC40 screen settings")
        elif screen:
            raise ValueError("Unexpected screening of a control run")
        results[name] = dict(
            wall_seconds=wall, peak_rss_MiB=rss, stages=stats["seconds"],
            tests=stats["bonferroni_tests"], threshold=stats["raw_p_threshold"],
            unqueried=stats.get("complete_unqueried"), screen=screen,
            hierarchy=stats.get("hierarchy_metrics"), effects=stats["beta_status"],
            unresolved=stats.get("complete_decisions", {}).get("0", 0),
            unscored_failures=stats.get("search_counts", {}).get("unscored_failures", 0),
            significant=len(rows), planted_hits=len(hits[name] & truth.keys()),
            correct_sign=sum(r["beta_status"] == "OK" and float(r["beta"])*truth[k] > 0
                             for k, r in rows.items() if k in truth),
            outside_planted=sorted(hits[name] - truth.keys()))
        print(f"{seed} {width} {name}: {len(rows)} hits, {wall:.2f}s, {rss:.0f} MiB", flush=True)
    reference = hits["exhaustive"]
    for name, result in results.items():
        recovery = len(hits[name] & reference)/len(reference) if reference else None
        result.update(recovery=recovery, meets_target=recovery >= .99 if reference else None,
                      missed=sorted(reference-hits[name]), extra=sorted(hits[name]-reference),
                      speedup=results["exhaustive"]["wall_seconds"]/result["wall_seconds"])
    return dict(seed=seed, noise=noise, width=width, planted=len(truth), lineage=lineage,
                eligible_planted=eligible,
                reference_hits=sorted(reference), runs=results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--seeds", type=int, nargs="+", default=[712, 713, 714])
    p.add_argument("--noise", type=int, nargs="+", default=[32])
    p.add_argument("--retain", type=float, nargs="+", default=[.10])
    p.add_argument("--lineage", action="store_true",
                   help="Generate related calls within four-tip clades to stress PC screening.")
    args = p.parse_args()
    if (args.out.exists() or min(args.seeds + args.noise) < 0 or
            any(not 0 < f <= 1 for f in args.retain)):
        p.error("Use a fresh directory, nonnegative seeds and noise counts, and fractions in (0, 1]")
    args.out.mkdir(parents=True)
    trials = []
    for noise in dict.fromkeys(args.noise):
        for seed in dict.fromkeys(args.seeds):
            with tempfile.TemporaryDirectory() as tmp:
                result = trial(Path(tmp), seed, noise, args.retain, len(trials), args.lineage)
            atomic_json(args.out/f"panel-{noise}-{seed}.json", result)
            trials.append(result)
    atomic_json(args.out/"report.json", dict(python=platform.python_version(), system=platform.system(),
                numpy=np.__version__, scipy=scipy.__version__, workers=1, samples=192, trials=trials))


if __name__ == "__main__":
    main()
