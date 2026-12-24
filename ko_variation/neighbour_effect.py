"""Experimental frozen working-model estimates, with deterministic full-fit audits."""
from collections import defaultdict

import numpy as np
from scipy.special import logit

from .local_fit import Projection, centre, sparse_updates

# Engineering guards, not confidence intervals or hypothesis thresholds.
MAX_AUDIT_ERROR = .10
MIN_GROUP = 4


def frozen(cache, anchor, X):
    """One weighted fit per neighbour, sharing the final anchor PQL working model."""
    Q = Projection(cache)
    mu = cache["mu"]
    z = logit(mu) + (cache["y"]-mu)/cache["weights"]
    qa = Q.apply(anchor)
    qz = Q.apply(z)
    # Downsize batches when the union of changed positions is large.
    if np.count_nonzero(np.any(X != anchor, axis=0)) > 64 and len(X) > 1:
        return np.concatenate([frozen_values(Q, anchor, qa, qz, row[None, :]) for row in X])
    return frozen_values(Q, anchor, qa, qz, X)


def frozen_values(Q, anchor, qa, qz, X):
    u, v = sparse_updates(Q, anchor, qa, qz, X)
    return np.divide(u, v, out=np.full(len(X), np.nan), where=v > 1e-6)


def estimate(models, job):
    """One directed response. Never cross a mask or use an approximation as anchor."""
    v, predictors = job
    ids = np.asarray(predictors)
    y = models.calls[models.reps[v]]
    X = models.calls[models.reps[ids]]
    buckets = defaultdict(list)
    for i, mask in enumerate((X >= 0) & (y >= 0)):
        buckets[mask.tobytes()].append(i)
    results = {}

    def refit(i):
        retained = {}
        u = int(ids[i])
        row = models.effect((u, v), retained)
        results[i] = (*row, None, None, None)
        return row[2], retained.get("cache")

    def refine(indices, block, level=0):
        if len(indices) < MIN_GROUP or level >= 8:
            for i in indices:
                refit(i)
            return
        mid = centre(block)
        anchor = block[mid]
        distance = np.count_nonzero(block != anchor, axis=1)
        near = distance <= min(8, max(1, block.shape[1]//64))
        if near.sum() < MIN_GROUP:
            cut = len(indices)//2
            refine(indices[:cut], block[:cut], level+1)
            refine(indices[cut:], block[cut:], level+1)
            return
        if (~near).any():
            refine(indices[~near], block[~near], level+1)
        root = indices[mid]
        value, cache = refit(root)
        near[mid] = False
        members, local, distances = indices[near], block[near], distance[near]
        if cache is None:
            refine(members, local, level+1)
            return
        try:
            approx = frozen(cache, anchor, np.vstack((anchor, local)))
        except (ArithmeticError, np.linalg.LinAlgError):
            refine(members, local, level+1)
            return
        if not np.isclose(approx[0], value, atol=1e-6, rtol=1e-6):
            refine(members, local, level+1)
            return
        approx = approx[1:]
        good = np.isfinite(approx) & (approx * value > 0)
        # A distant member plus a reproducible uniform sample. Return their full estimates.
        rng = np.random.default_rng([int(v), int(ids[root]), len(members)])
        audit = set(rng.choice(len(members), int(np.ceil(len(members)/32)), replace=False).tolist())
        audit.add(int(distances.argmax()))
        accepted = True
        for j in sorted(audit):
            i = members[j]
            actual, _ = refit(i)
            error = None
            if actual is not None and np.isfinite(approx[j]):
                error = float(abs(actual-approx[j]))
            if error is None or error > MAX_AUDIT_ERROR or actual * approx[j] <= 0:
                accepted = False
            results[i] = (*results[i][:5], int(ids[root]), int(distances[j]), error)
        retry = []
        for j, i in enumerate(members):
            if j in audit:
                continue
            if accepted and good[j]:
                results[i] = (int(ids[i]), v, float(approx[j]), "OK", "NEIGHBOUR",
                              int(ids[root]), int(distances[j]), None)
            else:
                retry.append(j)
        if retry:
            refine(members[retry], local[retry], level+1)

    for key, rows in buckets.items():
        mask = np.frombuffer(key, dtype=bool)
        # Require support in every cell even if the caller relaxed the discovery gate.
        block, target = X[rows][:, mask], y[mask]
        support = np.minimum.reduce([((block == a) & (target == b)).sum(1)
                                     for a in (0, 1) for b in (0, 1)])
        valid = support >= 5
        names = np.asarray(rows)
        for i in names[~valid]:
            refit(i)
        if valid.any():
            refine(names[valid], block[valid])
    # Recursive closures would otherwise pin the model and its mapped files until GC.
    del refine
    return [results[i] for i in range(len(ids))]
