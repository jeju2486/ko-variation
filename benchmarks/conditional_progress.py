"""Read committed Tool 1 counters without loading the graph, tree or fitted hits."""
import argparse
from collections import Counter
from contextlib import closing
import json
from pathlib import Path
import sqlite3


def report(rows):
    counts = Counter()
    maximum = timed = 0
    for i, raw in rows:
        stats = json.loads(raw)
        stats.setdefault("candidate_visits", i)  # Before margin pruning every earlier ID was visited.
        counts.update(stats)
        timed += "eligibility_ns" in stats
        maximum = max(maximum, stats.get("null_fits", 0))
    n = len(rows)
    print(f"Responses {n:,}   |   null fits/response {counts['null_fits']/n:,.2f}   |   max {maximum:,}")
    keys = ["candidate_visits", "eligible_labels", "null_fits", "rejected_by_bound",
            "exact_scores", "distal", "effect_fits", "failed_effect_labels"]
    if timed:
        keys.extend(("null_cache_hits", "subset_builds", "subset_hits", "complement_views",
                     "tree_fallbacks", "dense_subset_builds", "dense_subset_hits", "refinement_rejected"))
    for key in keys:
        print(f"  {key:22} {counts[key]:>14,}")
    if timed:
        print(f"Summed worker seconds for {timed:,}/{n:,} timed responses (overlapping workers)")
        for phase in ("eligibility", "subset", "null", "null_reuse", "score", "distance", "effect"):
            print(f"  {phase:22} {counts[phase+'_ns']/1e9:>14,.2f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="Conditional results directory")
    path = (parser.parse_args().results / "conditional.sqlite").resolve()
    # Use SQLite's normal read locking. Release the snapshot before decoding JSON.
    try:
        with closing(sqlite3.connect(path.as_uri()+"?mode=ro", uri=True)) as db:
            rows = db.execute("SELECT i, stats FROM done ORDER BY i DESC").fetchall()
    except sqlite3.Error as error:
        parser.exit(1, f"Cannot read {path}: {error}\n")
    print(f"[Tool 1] {path}")
    if not rows:
        print("No committed responses yet.")
        return
    report(rows)
    if len(rows) > 1000:
        print("\nHighest 1,000 committed response indices (workers can finish out of order)")
        report(rows[:1000])


if __name__ == "__main__":
    main()
