"""Read-only sampled replay of completed bounded profile scores, before distance filtering."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import math
from pathlib import Path
import random

from threadpoolctl import threadpool_limits

from ko_variation import cleaner, conditional as c, profiles
from ko_variation.dataset import digest, fingerprints, read_json


# Revision 3 inputs from the preceding release (21bcf65, LF and CRLF).
# Its loaders used the same full carriage masks for non-regional graphs.
PRE_REGIONAL = {
    "cleaner": ("a4da2d7aa1dc90f1fb6d3cc4abb116fd262519acb46123b277123e1dd1107464",
                "6834cce136e3d83f129272ba0b89a0f062cecf932429470f96b84d205b149d66"),
    "conditional": ("3c986ca9e58946098b43f6f5abccd82926cacc3b4d62cafa5a4c06f3b6b9205a",
                    "16d0743c023e0d18e7fc9afcbf6cf22e9bbcc536f2eed11a7acedabedb1cd5ea"),
    "profiles": ("ffab5ac0b69acfc1970096f6b170dde84ec0a3fc2703046f57da25267b3d48d9",
                 "7f5ed20d935e25aed94bf31b5c7391463b13ce31a4bd47782df137357fe6d074"),
}


def exported(results, groups):
    indices = {tuple(f): i for i, (_, labels) in enumerate(groups) for f in labels}
    saved = defaultdict(dict)
    failed = set()
    with gzip.open(results/"conditional.tsv.gz", "rt", encoding="utf8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            i, j = (indices[row[s+"_locus"], row[s+"_kind"], row[s]] for s in ("response", "predictor"))
            if row["status"] != "OK":
                failed.add(i)
            saved[i][j] = (row["test_id"], row["status"], float(row["p_score"]) if row["p_score"] else None)
    return saved, failed


def category(groups, i, j):
    return ("CC", "mixed", "VV")[int(groups[i][0].variant)+int(groups[j][0].variant)]


def component_families(groups):
    carriage = c.family_size([(p, fs) for p, fs in groups if not p.variant])
    variants = c.family_size([(p, fs) for p, fs in groups if p.variant])
    return {"CC": carriage, "mixed": c.family_size(groups)-carriage-variants, "VV": variants}


def sample(groups, minimum, count, seed):
    """Choose eligible response indices by component, before looking at scores."""
    indices = list(range(len(groups)))
    random.Random(seed).shuffle(indices)
    taken = Counter()
    selected = set()
    for i in indices:
        y, labels = groups[i]
        if min(y.bits.bit_count(), (y.mask ^ y.bits).bit_count()) < 2*minimum:
            continue
        wanted = {"mixed", "VV"} if y.variant else {"CC"}
        wanted = {k for k in wanted if taken[k] < count}
        if not wanted:
            continue
        for j, _ in c.scalar_passing(groups, i, minimum):
            kind = category(groups, i, j)
            if kind in wanted and any(a.locus != b.locus for a in labels for b in groups[j][1]):
                selected.add(i)
                taken[kind] += 1
                wanted.remove(kind)
                if not wanted:
                    break
        if sum(taken.values()) == 3*count:
            break
    return selected


def unpack(hits, threshold):
    scores = {}
    for test, score, pairs, _, _ in hits:
        ok = score.status == "OK"
        if ok and not 0 <= score.p_score <= 1:
            raise ValueError(f"Invalid score for {test}")
        if not ok or score.p_score <= threshold:
            for j, _ in pairs:
                scores[j] = (test, score.status, float(score.p_score) if ok else None)
    return scores


def compare(reference, observed, label):
    errors = Counter()
    for j in reference.keys() | observed.keys():
        expected, got = reference.get(j), observed.get(j)
        if not expected or not got or expected[:2] != got[:2]:
            errors[label+"_decision"] += 1
        elif expected[2] is not None and not math.isclose(expected[2], got[2], rel_tol=1e-6, abs_tol=1e-300):
            errors[label+"_p"] += 1
    return errors


def replay(args):
    results = args.results
    ident = read_json(results/"conditional_identity.json")
    summary = read_json(results/"conditional_summary.json")
    settings = ident["settings"]
    graph = cleaner.graph_folder(args.input)
    if (ident["revision"] != profiles.revision(ident["dataset"], False) or settings["search"] != "bounded" or
            settings["null_backend"] != "tree" or summary.get("include_snps", True)):
        raise ValueError("Expected a completed bounded tree run with profiles only")
    if (not graph or profiles.input_hashes(graph) != ident["dataset"] or
            summary["dataset"] != ident["dataset"]["graph.json"] or digest(args.tree) != ident["tree"] or
            digest(results/"conditional.tsv.gz") != summary["associations_digest"] or
            digest(results/"conditional_features.tsv.gz") != summary["features_digest"]):
        raise ValueError("Run identity mismatch. Check the original tree, DBG inputs and exports.")
    current = fingerprints(*ident["code"])
    if any(current[k] != v and not (ident["revision"] == 3 and v in PRE_REGIONAL.get(k, ()))
           for k, v in ident["code"].items()):
        raise ValueError("Calculation code differs from the saved run. Use its original revision.")
    samples, groups, spans = cleaner.load(graph, settings["min_maf"], analysis=profiles.select(graph, "profiles"))
    del spans
    k, threshold = settings["min_cell_count"], summary["threshold"]
    if not threshold or threshold != settings["alpha"]/max(1, c.family_size(groups)):
        raise ValueError("No tests or inconsistent family threshold")
    families = component_families(groups)
    alternative = {name: settings["alpha"]/(3*n) if n else 0 for name, n in families.items()}
    print("Cross-locus family sizes", families, "· exploratory equal alpha split", alternative)
    saved, failures = exported(results, groups)
    chosen = sample(groups, k, args.responses, args.seed)
    print(f"Random eligible responses {len(chosen)}, failed responses {len(failures)}. "
          "Failures included separately in the replay. Counts below cover the union.", flush=True)
    if not chosen and not failures:
        raise ValueError("No eligible responses to replay")
    bounded = c.make_scorer(groups, c.ConditionalNulls(None, samples, args.tree, True), k, threshold)
    # Threshold 1 retains every score in memory for one response. Scalar eligibility,
    # original response orientation, no bound, complement reuse or score filtering.
    exact = c.make_scorer(groups, c.ConditionalNulls(None, samples, args.tree, False), k, 1.0)
    errors, totals = Counter(), Counter()
    counts, minima = defaultdict(Counter), {}
    for i in sorted(chosen | failures):
        _, stats, accelerated = bounded(i)
        _, direct, all_scores = exact(i)
        if stats["eligible_labels"] != direct["eligible_labels"]:
            errors["eligibility"] += 1
        totals.update({name: stats[name] for name in ("eligible_labels", "rejected_by_bound", "refinement_rejected")})
        reference = unpack(all_scores, threshold)
        differences = compare(reference, unpack(accelerated, threshold), "bounded")
        differences.update(compare(reference, saved[i], "export"))
        errors.update(differences)
        for j, (_, status, p) in unpack(all_scores, 1.0).items():
            kind = category(groups, i, j)
            counts[kind]["pattern_pairs"] += 1
            if status != "OK":
                counts[kind]["failed"] += 1
            else:
                minima[kind] = min(minima.get(kind, 1.0), p)
                counts[kind]["significant"] += int(p <= threshold)
                counts[kind]["equal_split"] += int(p <= alternative[kind])
                counts[kind]["within_10x_above"] += int(threshold < p <= 10*threshold)
        print(f"Response {i} · eligible labels {direct['eligible_labels']:,} · "
              f"rejected designs {stats['rejected_by_bound']:,} · differences {dict(differences)}", flush=True)
    print("Original threshold", threshold, "· bounded replay", dict(totals))
    for kind in ("CC", "mixed", "VV"):
        print(kind, dict(counts[kind]), "minimum exact p", minima.get(kind))
    print("Discrepancies", dict(errors), "· sampled replay only, not a power estimate")
    return int(bool(errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "results", "tree"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--responses", type=int, default=3, help="Target random responses per component")
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()
    if args.responses < 1:
        parser.error("Use at least one response per component")
    with threadpool_limits(limits=1):
        return replay(args)


if __name__ == "__main__":
    raise SystemExit(main())
