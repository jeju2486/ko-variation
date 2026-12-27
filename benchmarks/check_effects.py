"""Read-only, uniform sample of published NEIGHBOUR pattern pairs for dense refits."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import random

import numpy as np
from threadpoolctl import threadpool_limits

from ko_variation.dataset import read_json, fingerprints
from ko_variation.discovery_store import digest
from ko_variation.locus_models import Models
from ko_variation.neighbour_effect import MAX_AUDIT_ERROR


def errors(pairs):
    if not pairs:
        return {"compared": 0}
    estimate, full = np.asarray(pairs).T
    delta = np.abs(estimate-full)
    return dict(compared=len(pairs), mean=float(delta.mean()), median=float(np.median(delta)),
                p95=float(np.quantile(delta, .95)), p99=float(np.quantile(delta, .99)),
                maximum=float(delta.max()), above_tolerance=int((delta > MAX_AUDIT_ERROR).sum()),
                sign_changes=int((np.sign(estimate) != np.sign(full)).sum()))


def check(folder, size, seed):
    summary = read_json(folder/"calculation_summary.json")
    identity = read_json(folder/"calculation_identity.json")
    if identity["settings"]["effect_backend"] != "neighbour":
        raise ValueError("Expected a neighbour calculation")
    work = folder/"checkpoints"
    for name, sha in fingerprints("glmm", "locus_models", "neighbour_effect").items():
        if identity["code"][name] != sha:
            raise ValueError(f"Different fitting code: {name}")
    for name, sha in read_json(work/"prepared.json")["files"].items():
        if digest(work/name) != sha:
            raise ValueError(f"Changed calculation checkpoint: {name}")
    path = folder/"effect_sizes.tsv.gz"
    if digest(path) != summary["effects_digest"]:
        raise ValueError("Effect export changed")
    # Reservoir sampling avoids array-sized lists, repeated locus rows and internal audits.
    rng = random.Random(seed)
    sample, total = [], 0
    with gzip.open(path, "rt", encoding="utf8", newline="") as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            if r["method"] != "NEIGHBOUR" or r["status"] != "OK":
                continue
            total += 1
            j = total-1 if total <= size else rng.randrange(total)
            if j < size:
                pair = (int(r["predictor_pattern"]), int(r["response_pattern"]),
                        float(r["beta"]), int(r["changed_samples"]))
                sample[j:j+1] = [pair]
    models = Models(work)
    compared, failures = [], Counter()
    by_distance = defaultdict(list)
    with threadpool_limits(limits=1):
        for u, v, estimate, distance in sample:
            _, _, full, status, _ = models.effect((u,v))
            if status == "OK":
                compared.append((estimate, full))
                by_distance[distance].append((estimate, full))
            else:
                failures[status] += 1
    return dict(seed=seed, tolerance=MAX_AUDIT_ERROR, effects_digest=summary["effects_digest"],
                by_hamming_distance={d:errors(rows) for d, rows in sorted(by_distance.items())},
                population=total, sampled=len(sample), failed=dict(failures), **errors(compared))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--size", type=int, default=100)
    parser.add_argument("--seed", type=int, default=4703)
    args = parser.parse_args()
    if args.size < 1:
        parser.error("Sample size must be positive")
    print(json.dumps(check(args.results, args.size, args.seed), indent=2, allow_nan=False))
