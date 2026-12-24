"""Lossless similarity buckets and a cut-off-independent placement index."""
from collections import Counter

import numpy as np

from .dataset import file_rows

POPCOUNT = np.array([i.bit_count() for i in range(256)], dtype=np.uint8)


def pattern_order(folder, shape, representatives=None):
    """Sort by exact missing mask and then packed binary calls, without a pair matrix."""
    packed = (shape[0], (shape[1]+7)//8)
    x = np.memmap(folder/"presence.bin", "u1", "r", shape=packed)
    m = np.memmap(folder/"missing.bin", "u1", "r", shape=packed)
    if representatives is None:
        representatives = np.arange(shape[0])
    # Sort compact fixed-width records. Equal masks are contiguous.
    width = packed[1]*2
    keys = np.empty(len(representatives), dtype=f"V{width}")
    for start in range(0, len(keys), 4096):
        ids = representatives[start:start+4096]
        keys[start:start+len(ids)] = np.column_stack((m[ids], x[ids])).view(keys.dtype).ravel()
    idx = keys.argsort(kind="stable")
    unique = np.r_[True, keys[idx[1:]] != keys[idx[:-1]]]
    return representatives[idx[unique]]


def build(folder, shape):
    """Store exact per-sample coordinates and packed bits for measured placements."""
    order = pattern_order(folder, shape)
    np.save(folder/"similar_loci.npy", order)
    chrom = np.lib.format.open_memmap(folder/"placed_contig.npy", "w+", dtype="i4", shape=shape)
    start = np.lib.format.open_memmap(folder/"placed_start.npy", "w+", dtype="i8", shape=shape)
    chrom[:] = 0
    for rows in file_rows(folder/"occurrences.bin"):
        rows = rows[(rows["locus"] >= 0) & (rows["evidence"] != 3)]
        index = rows["locus"], rows["sample"]
        chrom[index], start[index] = rows["contig"], rows["start"]
    packed = (shape[0], (shape[1]+7)//8)
    calls = np.memmap(folder/"presence.bin", "u1", "r", shape=packed)
    missing = np.memmap(folder/"missing.bin", "u1", "r", shape=packed)
    with (folder/"placed.bin").open("wb") as stream:
        for i in range(0, shape[0], 4096):
            np.packbits(chrom[i:i+4096] > 0, axis=1).tofile(stream)
    distances = Counter()
    masks = 1
    for i in range(1, len(order), 4096):
        b = order[i:i+4096]
        a = order[i-1:i-1+len(b)]
        same = (missing[a] == missing[b]).all(axis=1)
        masks += int((~same).sum())
        distances.update(POPCOUNT[calls[a[same]] ^ calls[b[same]]].sum(1).tolist())
    return dict(distinct_calls_and_masks=len(order), distinct_masks=masks,
                adjacent_hamming=dict(sorted(distances.items())))


def indexed_gaps(folder, shape, lengths, circles, skipped):
    """Intersect compact sample sets before gathering any physical coordinates."""
    packed = (shape[0], (shape[1]+7)//8)
    x, m, placed = (np.memmap(folder/name, "u1", "r", shape=packed)
                    for name in ("presence.bin", "missing.bin", "placed.bin"))
    skip = np.packbits(skipped)
    chrom = np.load(folder/"placed_contig.npy", mmap_mode="r")
    pos = np.load(folder/"placed_start.npy", mmap_mode="r")

    def count(bits):
        return POPCOUNT[bits].sum(axis=1, dtype=np.int64)

    def query(u, v):
        a, b = x[u], x[v]
        ma, mb = m[u], m[v]
        pa, pb = placed[u], placed[v]
        possible = (a | ma) & (b | mb)
        unchecked = count(possible & skip)
        inferred = count((a & ~pa) | (b & ~pb))
        pair, s = np.nonzero(np.unpackbits(pa & pb & a & b, axis=1))
        left, right = u[pair], v[pair]
        same = chrom[left, s] == chrom[right, s]
        pair, s, left, right = (item[same] for item in (pair, s, left, right))
        i, j = pos[left, s], pos[right, s]
        earlier = i <= j
        first, last = np.where(earlier, left, right), np.where(earlier, right, left)
        sep = np.abs(j-i)
        gap = sep-lengths[first]
        ring = circles[chrom[left, s]]
        gap = np.where(ring > 0, np.minimum(gap, ring-sep-lengths[last]), gap)
        minima = np.full(len(u), np.iinfo(np.int64).max)
        np.minimum.at(minima, pair, np.maximum(gap, 0))
        known = np.bincount(pair, minlength=len(u))
        unknown = count(possible)-known-unchecked
        return zip((int(d) if n else None for d, n in zip(minima, known)),
                   count(a & b), known, unknown, unchecked, count(ma | mb), inferred)
    return query
