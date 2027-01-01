"""Small planted/null profile panels. Compare multiplicity policies on identical exact scores."""
import argparse
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from threadpoolctl import threadpool_limits

from benchmarks.conditional_production import inputs
from benchmarks.conditional_replay import category, component_families, unpack
from ko_variation import cleaner, conditional as c, profiles

TRUTH = {"CC": {"AB"}, "mixed": {"EF", "GH"}, "VV": {"CD"}}


def panel(run, n, seed, null, families, flip):
    tree = inputs(run, n, seed, null, flip=flip)
    graph = run/"graph"
    samples, groups, _ = cleaner.load(graph, .05, analysis=profiles.select(graph, "profiles"))
    sizes = families or component_families(groups)
    score = c.make_scorer(groups, c.ConditionalNulls(None, samples, tree, False), 20, 1.0)
    eligible, hits = set(), set()
    failures = 0
    for i, (_, labels) in enumerate(groups):
        for j, (_, status, p) in unpack(score(i)[2], 1.0).items():
            kind = category(groups, i, j)
            pairs = {"".join(sorted((a.locus, b.locus))) for a in labels for b in groups[j][1]
                     if a.locus != b.locus}
            eligible.update((kind, pair) for pair in pairs)
            if status != "OK":
                failures += 1
                continue
            for policy, denominator in (("global", sum(sizes.values())), ("split", 3*sizes[kind])):
                if p <= .05/denominator:
                    hits.update((policy, kind, pair) for pair in pairs)
    return eligible, hits, failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=613)
    parser.add_argument("--panels", type=int, default=10, help="Replicates per planted and null condition")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--flip", type=float, default=.23,
                        help="Probability that linked binary states differ, from 0 to below 0.5")
    parser.add_argument("--families", nargs=3, type=int, metavar=("CC", "MIXED", "VV"),
                        help="Use external label counts for thresholds only")
    args = parser.parse_args()
    if not 0 <= args.flip < .5:
        parser.error("Expected 0 <= flip < 0.5")
    if args.panels < 1 or args.samples < 80 or args.seed < 0 or (args.families and min(args.families) < 1):
        parser.error("Require positive counts, nonnegative seed and >=80 samples")
    sizes = dict(zip(TRUTH, args.families)) if args.families else None
    print(f"Pre-distance locus pairs, n={args.samples}, flip={args.flip}, seed={args.seed}. Family sizes:",
          sizes or "synthetic panel")
    print("External sizes change cutoffs only. Null counts cover the small simulated panel.")
    totals = {k: Counter() for k in TRUTH}
    failures = 0
    with threadpool_limits(limits=1):
        for r in range(args.panels):
            for null in (False, True):
                with TemporaryDirectory() as tmp:
                    eligible, hits, failed = panel(Path(tmp)/"run", args.samples, args.seed+2*r+int(null),
                                                   null, sizes, args.flip)
                failures += failed
                for kind, truth in TRUTH.items():
                    stats = totals[kind]
                    if not null:
                        stats["planted"] += len(truth)
                        stats["eligible"] += sum((kind, x) in eligible for x in truth)
                    for policy in ("global", "split"):
                        found = {x for method, k, x in hits if method == policy and k == kind}
                        if null:
                            stats[policy+"_null_panels_with_hit"] += int(bool(found))
                        else:
                            stats[policy+"_recovered"] += len(found & truth)
                            stats[policy+"_other"] += len(found - truth)
    print(f"{args.panels} planted and {args.panels} null panels, {failures} failed pattern pairs")
    for kind, counts in totals.items():
        print(kind, dict(counts))


if __name__ == "__main__":
    main()
