"""Pattern-level inference for locus calls, including pairwise missingness."""
from __future__ import annotations

from collections import defaultdict
import csv
from functools import lru_cache
import gzip
import json
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from . import glmm
from .discovery_execution import batches, bounded_map
from .discovery_store import write_gzip


def index_patterns(work, out, samples, maf, *, write_fasta=True):
    calls = np.load(work / "calls.npy", mmap_mode="r")
    indices, representatives = {}, []
    patterns = np.full(len(calls), -1, dtype=np.int64)
    missing = 0

    def rows():
        nonlocal missing
        for i, row in enumerate(calls):
            n0, n1 = int((row == 0).sum()), int((row == 1).sum())
            na = len(row)-n0-n1
            missing += na
            if min(n0, n1) > 0 and min(n0, n1) >= maf*(n0+n1):
                key = np.packbits([row == 1, row < 0], axis=1).tobytes()
                if key not in indices:
                    indices[key] = len(representatives)
                    representatives.append(i)
                patterns[i] = indices[key]
            yield i, int(patterns[i]) if patterns[i] >= 0 else None, n1, n0, na

    write_gzip(out / "patterns.tsv.gz", ["locus", "pattern", "present", "absent", "missing"], rows())
    np.save(work / "patterns.npy", patterns)
    reps = np.array(representatives, dtype=np.int64)
    np.save(work / "representatives.npy", reps)
    complete = np.ones(len(reps), dtype=bool)
    for start in range(0, len(reps), 4096):
        complete[start:start+4096] = (calls[reps[start:start+4096]] >= 0).all(axis=1)
    np.save(work / "complete.npy", complete)
    # Only scan_complete uses this interchange file.
    if write_fasta:
        with (work / "complete.fa").open("wb") as stream:
            for name, row in zip(samples, calls.T):
                stream.write(b">" + name.encode() + b"\n")
                stream.write(np.where(row[reps[complete]] == 1, b"C", b"A").tobytes() + b"\n")
    return dict(patterns=len(reps), complete_patterns=int(complete.sum()), missing_calls=missing,
                retained_loci=int((patterns >= 0).sum()))


def scan_complete(args, work, family, count):
    if count < 2:
        return {}
    from .discovery import main as discover
    folder = work / "complete"
    options = ["--fasta", str(work / "complete.fa"), "--tree", str(args.tree),
               "--out", str(folder), "--bonferroni-tests", str(family),
               "--alpha", str(args.alpha), "--min-maf", "0",
               "--min-cell-count", str(args.min_cell_count),
               "--screen-p", str(max(.001, args.alpha / family)),
               "--search", args.search, "--threads", str(args.threads),
               "--null-backend", args.null_backend, "--resume-if-present"]
    if args.coarse_screen is not None:
        options += ["--coarse-screen", args.coarse_screen]
    if args.coarse_retain is not None:
        options += ["--coarse-retain", str(args.coarse_retain)]
    if args.memory_gb:
        options += ["--memory-gb", str(args.memory_gb)]
    discover(options)
    result = json.loads((folder / "run_summary.json").read_text())
    if result["unique_patterns"] != count or result["bonferroni_tests"] != family:
        raise ValueError("Inconsistent complete-pattern family")
    return result


def complete_hits(work):
    ids = np.flatnonzero(np.load(work / "complete.npy"))
    if len(ids) < 2:
        return
    with gzip.open(work / "complete" / "associations.tsv.gz", "rt", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            a, b = int(row["predictor_pattern"]), int(row["response_pattern"])
            yield int(ids[a]), int(ids[b]), row["p_exact"], row["p_lower"], row["p_upper"]


class Models:
    """Caches are private to a worker. Cohort membership is part of every key."""

    def __init__(self, work, tree_path=None, samples=None, engine="numba",
                 tree_nulls=False, tree_effects=False):
        covariance = np.load(work / "covariance.npy", mmap_mode="r")
        calls = self.calls = np.load(work / "calls.npy", mmap_mode="r")
        reps = self.reps = np.load(work / "representatives.npy")
        self.complete = np.load(work / "complete.npy")
        if (work/"active.npy").exists():
            from .bounded_loci import row_counts
            self.rank = np.argsort(np.load(work/"sorted_patterns.npy"))
            self.binary = np.load(work/"binary.npy", mmap_mode="r")
            self.presence_counts = None
            if self.complete.all():
                # Derive once per worker from both new and existing checkpoints.
                self.presence_counts = np.empty(len(reps), dtype=np.int64)
                for start in range(0, len(reps), 4096):
                    section = slice(start, start+4096)
                    self.presence_counts[section] = row_counts(self.binary[section, 1])
            self.nodes = np.load(work/"nodes.npy").tolist()
            self.members = np.load(work/"members.npy", mmap_mode="r")
            self.roots = np.load(work/"roots.npy").tolist()
            self.small = np.load(work/"small.npy")
        self.partial = np.flatnonzero(~self.complete)
        self.depth = covariance.diagonal().copy()

        # Do not cache bound methods: their reference cycle keeps mapped files open.
        @lru_cache(maxsize=2)
        def cohort(key):
            mask = np.frombuffer(key, dtype=bool)
            sub = covariance[np.ix_(mask, mask)]
            # Same normalisation as constructing a tree for the retained samples.
            K, _ = glmm.prepare_kinship(sub / sub.diagonal().mean())
            return K, glmm.prepare_kinship_eigensystem(K)

        @lru_cache(maxsize=2)
        def null(response, key):
            mask = np.frombuffer(key, dtype=bool)
            y = calls[reps[response], mask]
            if tree_nulls:
                K = covariance[np.ix_(mask, mask)]
                K /= K.diagonal().mean()
                return glmm.fit_null_glmm(response, y, K, tree_algebra=tree(key)[0])
            K, eigen = cohort(key)
            return glmm.fit_null_glmm(response, y, K, kinship_eigensystem=eigen)

        @lru_cache(maxsize=2)
        def tree(key):
            from .tree_null import TreeAlgebra
            names = [s for s, keep in zip(samples, np.frombuffer(key, dtype=bool)) if keep]
            algebra = TreeAlgebra.from_newick(tree_path, names, engine=engine)
            shared = bool(np.any((algebra.tip < 0) & (algebra.length > 1e-14)))
            return algebra, shared

        self.cohort, self.null = cohort, null
        self.tree = tree if tree_effects else None

    def score(self, job, timing=None):
        start_time = perf_counter()
        response, start, end, minimum, threshold = job
        y = self.calls[self.reps[response]]
        ids = self.partial[start:end] if self.complete[response] else np.arange(start, end)
        x = self.calls[self.reps[ids]]
        joint = (x >= 0) & (y >= 0)
        cell_min = np.minimum.reduce([((x == a) & (y == b)).sum(axis=1)
                                     for a in (0, 1) for b in (0, 1)])
        groups = defaultdict(list)
        for j in np.flatnonzero((cell_min >= minimum) & (joint.sum(axis=1) >= 4)):
            groups[joint[j].tobytes()].append(j)
        hits, failures = [], []
        if timing is not None:
            timing["eligibility"] = perf_counter()-start_time
        for key, group in groups.items():
            if not self.depth[np.frombuffer(key, dtype=bool)].any():
                failures.extend((int(ids[j]), response, "ZERO_TREE_DEPTH") for j in group)
                continue
            tick = perf_counter()
            fit, cache = self.null(response, key)
            if timing is not None:
                timing["null"] += perf_counter()-tick
            if not fit.converged or fit.status != "OK":
                failures.extend((int(ids[j]), response, fit.status) for j in group)
                continue
            X = x[group][:, np.frombuffer(key, dtype=bool)].T
            tick = perf_counter()
            scores = glmm.score_predictor_block(X, cache, compute_spa_adjustment=False)
            if timing is not None:
                timing["direct"] += perf_counter()-tick
            for j, score in zip(group, scores):
                if score.status != "OK":
                    failures.append((int(ids[j]), response, score.status))
                elif score.p_score <= threshold:
                    hits.append((int(ids[j]), response, float(score.p_score)))
        return response, start, len(ids), sum(map(len, groups.values())), hits, failures

    def effect(self, pair, retained=None):
        u, v = pair
        x, y = self.calls[self.reps[[u, v]]]
        keep = (x >= 0) & (y >= 0)
        x, y = x[keep], y[keep]
        if not self.depth[keep].any():
            return u, v, None, "ZERO_TREE_DEPTH", "NONE"
        if len(np.unique(2*x+y)) < 4:
            return u, v, None, "SEPARATION_OR_MONOMORPHIC", "NONE"
        method = "DENSE"
        if self.tree is not None:
            from .locus_tree import fit as fit_tree
            value = fit_tree(*self.tree(keep.tobytes()), x, y)
            if value is not None:
                return u, v, value, "OK", "TREE"
            method = "DENSE_FALLBACK"
        K, eigen = self.cohort(keep.tobytes())
        fit, cache = glmm.fit_logistic_mixed(y, K, covariates=x[:, None], kinship_eigensystem=eigen)
        if not fit.converged or fit.status != "OK":
            return u, v, None, fit.status, method
        variance = cache["M_inv"][1, 1]
        value = float(fit.beta[1])
        if fit.n_weights_clipped or not np.isfinite([value, variance]).all() or variance <= 0:
            return u, v, None, "UNSTABLE_EFFECT", method
        if retained is not None:
            retained["cache"] = cache
        return u, v, value, "OK", method


def initialize(work, tree_path, samples, tree_nulls, tree_effects):
    global _models
    threadpool_limits(limits=1)
    _models = Models(work, tree_path, samples, tree_nulls=tree_nulls, tree_effects=tree_effects)


def score(job):
    timing = dict(null=0., direct=0.)
    return _models.score(job, timing), timing


def effect(pair):
    return _models.effect(pair)


def scan_partial(db, pool, args, work, threshold):
    """Scan only pairs with at least one incomplete pattern. Persist hits and failures."""
    complete = np.load(work / "complete.npy")
    if complete.all():
        return
    def jobs():
        partial = 0
        for v, full in enumerate(complete):
            count = partial if full else v
            if count:
                done = {start for start, in db.execute("SELECT start FROM scanned WHERE v=?", (v,))}
                for j in range(0, count, 256):
                    if j not in done:
                        yield v, j, min(count, j+256), args.min_cell_count, threshold
            if not full:
                partial += 1
    results = bounded_map(pool, score, jobs(), args.threads, ordered=False)
    for batch in batches(results, 32):
        with db:
            for (v, first, n, eligible, hits, failures), timing in batch:
                db.executemany("INSERT INTO partial_hits VALUES(?,?,?)", hits)
                db.executemany("INSERT INTO failures VALUES(?,?,?)", failures)
                db.execute("INSERT INTO scanned VALUES(?,?,?,?,?,?,?)",
                           (v, first, n, eligible, timing["eligibility"], timing["null"], timing["direct"]))


def bounded_job(job):
    from .bounded_loci import evaluate
    return evaluate(_models, job)


def neighbour_job(job):
    from .neighbour_effect import estimate
    return estimate(_models, job)
