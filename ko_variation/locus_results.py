"""Physical gap evidence and expansion of significant pattern pairs."""
from itertools import chain, islice, product

import numpy as np

from .locus_calls import UNCHECKED
from .locus_models import complete_hits


def evidence(calls, chrom, start, lengths, circles, u, v, cutoff, *, masks=None):
    """Vectorized shortest uncovered gap between half-open intervals, by isolate."""
    a, b = chrom[u], chrom[v]
    x, y = calls[u], calls[v]
    if masks is not None:
        x, y = np.where(masks, -1, (x, y))
    present = (x == 1) & (y == 1)
    possible = (x != 0) & (y != 0)
    unchecked = possible & ((a == UNCHECKED) | (b == UNCHECKED))
    checked = present & (a == b) & (a > 0)
    unknown = possible & ~unchecked & ~checked
    # Unroll the second interval after the first. For circles compare both
    # complementary gaps, including intervals crossing the origin.
    i, j = start[u], start[v]
    p, q = np.minimum(i, j), np.maximum(i, j)
    first, last = lengths[u, None], lengths[v, None]
    e = p + np.where(i <= j, first, last)
    f = q + np.where(i <= j, last, first)
    gap = q-e
    ring = circles[np.maximum(a, 0)]
    gap = np.where(ring > 0, np.minimum(gap, ring+p-f), gap)
    gap = np.maximum(0, gap)
    minimum = np.where(checked, gap, np.iinfo(np.int64).max).min(axis=1)
    rows = zip(present.sum(1), checked.sum(1), unknown.sum(1), unchecked.sum(1),
               ((x < 0) | (y < 0)).sum(1), minimum)
    for both, known, missing, skipped, na, distance in rows:
        if not known:
            status, distance = "UNRESOLVED", None
        elif distance <= cutoff:
            status = "LOCAL"
        else:
            status = "DISTAL"
        yield status, distance, both, known, missing, skipped, na


def expanded(work, db, patterns, skip=0):
    members = [[] for _ in range(int(patterns.max())+1)]
    for locus in np.flatnonzero(patterns >= 0):
        members[patterns[locus]].append(int(locus))
    partial = db.execute("SELECT u,v,p,p,p FROM partial_hits ORDER BY v,u")
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='bounded_hits'").fetchone():
        hits = db.execute("SELECT u,v,p,lo,hi FROM bounded_hits ORDER BY v,u")
    else:
        hits = chain(complete_hits(work), partial)
    for a, b, p, low, high in hits:
        size = len(members[a]) * len(members[b])
        if skip >= size:
            skip -= size
            continue
        for x, y in islice(product(members[a], members[b]), skip, None):
            yield x, y, a, b, p, low, high
        skip = 0
    if skip:
        raise ValueError("Saved distance rows exceed expanded pair count")
