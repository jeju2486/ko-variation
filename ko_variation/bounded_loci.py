"""Exhaustive-coverage alternative to heuristic representative pruning in Tool 2."""
from collections import Counter, defaultdict
import json

import numpy as np
from scipy.special import chdtrc, chdtri

from . import glmm
from .discovery_execution import batches, bounded_map
from .discovery_store import write_gzip
from .local_fit import Projection, centre, sparse_updates
from .locus_index import POPCOUNT, pattern_order

BUCKET = 32


def prepare(folder, work, indexed=True):
    ids = np.load(work/"patterns.npy")
    calls = np.load(work/"calls.npy", mmap_mode="r")
    path = folder/"similar_loci.npy"
    loci = np.load(path) if indexed else pattern_order(folder, calls.shape)
    order = ids[loci]
    order = order[order >= 0]
    if not np.array_equal(np.sort(order), np.arange(ids.max()+1)):
        raise ValueError("Similarity index does not cover all retained patterns")
    np.save(work/"sorted_patterns.npy", order)
    packed = np.lib.format.open_memmap(work/"binary.npy", "w+", dtype="u1",
                                      shape=(len(order), 2, (calls.shape[1]+7)//8))
    reps = np.load(work/"representatives.npy")
    for start in range(0, len(reps), 4096):
        block = calls[reps[start:start+4096]]
        for state in (0, 1):
            packed[start:start+len(block), state] = np.packbits(block == state, axis=1)

    # The bounds hold on every subset of samples. A response with missing calls
    # can therefore reuse the same radius after intersecting its callable mask.
    summaries = np.full((len(order)//BUCKET, 2), -1, dtype=np.int64)
    for i, group in enumerate(order[:len(summaries)*BUCKET].reshape(-1, BUCKET)):
        X = calls[reps[group]]
        if np.any((X < 0) != (X[0] < 0)):
            continue
        anchor = centre(np.maximum(X, 0))
        radius = np.count_nonzero(X != X[anchor], axis=1).max()
        summaries[i] = group[anchor], radius
    np.save(work/"buckets.npy", summaries)


def eligibility(bits, response, ids, minimum):
    """Intersection counts in packed 0 / 1 sets. Missing belongs to neither set."""
    x, y = bits[ids], bits[response]
    passing = np.ones(len(ids), dtype=bool)
    popcount = getattr(np, "bitwise_count", POPCOUNT.__getitem__)
    for i,j in ((1,1), (0,1), (1,0), (0,0)):
        passing &= popcount(x[:, i] & y[j]).sum(1) >= minimum
        if not passing.any():
            return passing, None
    masks = (x[:,0] | x[:,1]) & (y[0] | y[1])
    if minimum == 0:
        passing &= popcount(masks).sum(1) >= 4
    return passing, masks


def interval(u, v, radius):
    """Outer score bounds under the same fitted null, W <= I/4 and K PSD."""
    # |delta' residual| <= k and ||delta||_Q <= sqrt(k)/2.
    root = np.sqrt(max(0., v))
    pad = np.sqrt(radius)/2
    if not np.isfinite(u+v) or root-pad <= 1e-5:
        return 0., np.inf
    return (max(0., abs(u)-radius)/(root+pad))**2, ((abs(u)+radius)/(root-pad))**2


def classify(X, ids, cache, critical, stats):
    """Yield (id, p, p_low, p_high, failure). Input has one common sample mask."""
    def ordinary(block, names):
        stats["direct"] += len(names)
        for i, result in zip(names, glmm.score_predictor_block(block.T, cache, compute_spa_adjustment=False)):
            if result.status != "OK":
                yield int(i), None, None, None, result.status
            elif result.p_score <= threshold:
                p = float(result.p_score)
                yield int(i), p, p, p, None

    threshold, cutoff = critical
    guard = 1e-7 * max(1., cutoff)
    if len(ids) < 4:
        yield from ordinary(X, ids)
        return
    try:
        projection = Projection(cache)
    except ArithmeticError:
        yield from ordinary(X, ids)
        return
    residual = cache["y"]-cache["mu"]

    def walk(block, names):
        if len(block) < 4:
            yield from ordinary(block, names)
            return
        a = block[centre(block)]
        qa = projection.apply(a)
        stats["anchor_projections"] += 1
        radius = int(np.count_nonzero(block != a, axis=1).max())
        lo, hi = interval(a @ residual, a @ qa, radius)
        if np.isfinite(hi) and hi < cutoff-guard:
            stats["bounded_negative"] += len(block)
            return
        if lo > cutoff+guard:
            stats["bounded_positive"] += len(block)
            pmin, pmax = float(chdtrc(1, hi)), float(chdtrc(1, lo))
            for i in names:
                yield int(i), None, pmin, pmax, None
            return
        # Limit the working submatrix. Split loose buckets recursively.
        if np.count_nonzero(np.any(block != a, axis=0)) > 32:
            if len(block) <= 16:
                yield from ordinary(block, names)
            else:
                mid = len(block)//2
                yield from walk(block[:mid], names[:mid])
                yield from walk(block[mid:], names[mid:])
            return
        u, v = sparse_updates(projection, a, qa, residual, block)
        score = u*u / np.maximum(v, 1e-12)
        verify = ((v <= 1e-6) | ~np.isfinite(score) | (np.abs(score-cutoff) <= guard))
        stats["incremental"] += int((~verify).sum())
        hits = (~verify) & (score > cutoff)
        for i, p in zip(names[hits], chdtrc(1, score[hits])):
            yield int(i), float(p), float(p), float(p), None
        if verify.any():
            yield from ordinary(block[verify], names[verify])

    for start in range(0, len(X), 128):
        yield from walk(X[start:start+128], ids[start:start+128])
    del walk


def prepass(models, response, start, end, minimum, critical, stats, hits):
    """Skip entire masks of 32 predictors when cell and score bounds both suffice."""
    ids = models.order[start:end]
    pending = ids < response
    for i in range(start//BUCKET, end//BUCKET):
        anchor, radius = models.buckets[i]
        if anchor < 0:
            continue
        sl = slice(i*BUCKET-start, (i+1)*BUCKET-start)
        group = ids[sl][pending[sl]]
        if len(group) < 4 or anchor >= response:
            continue
        a, y = models.calls[models.reps[[anchor,response]]]
        keep = (a >= 0) & (y >= 0)
        x = a[keep]
        counts = np.bincount(2*x+y[keep], minlength=4)
        n = len(group)
        partial = n if not keep.all() else 0
        if len(x) < 4 or counts.min()+radius < minimum:
            stats["block_ineligible"] += n
        else:
            if counts.min()-radius < max(1,minimum) or not models.depth[keep].any():
                continue
            fit, cache = models.null(response, keep.tobytes())
            if fit.status != "OK" or not fit.converged:
                continue
            result = glmm.score_predictor_block(x, cache, compute_spa_adjustment=False)[0]
            if result.status != "OK":
                continue
            lo, hi = interval(result.score_u, result.score_variance, int(radius))
            cutoff = critical[1]
            guard = 1e-7*max(1.,cutoff)
            if np.isfinite(hi) and hi < cutoff-guard:
                stats["bounded_negative"] += n
            elif lo > cutoff+guard:
                stats["bounded_positive"] += n
                pmin, pmax = float(chdtrc(1,hi)), float(chdtrc(1,lo))
                hits.extend((int(u), response, None, pmin, pmax) for u in group)
            else:
                continue
            stats.update(eligible=n, incomplete_eligible=partial, block_decided=n)
        stats.update(visited=n, incomplete_pairs=partial)
        pending[sl] = False
    return ids[pending]


def evaluate(models, job):
    response, start, end, minimum, critical = job
    stats, hits, errors = Counter(), [], []
    ids = prepass(models, response, start, end, minimum, critical, stats, hits)
    eligible, masks = eligibility(models.binary, response, ids, minimum)
    groups = defaultdict(list)
    if eligible.any():
        for i in np.flatnonzero(eligible):
            groups[masks[i].tobytes()].append(i)
    partial = ~models.complete[ids] | ~models.complete[response]
    stats.update(incomplete_pairs=int(partial.sum()), incomplete_eligible=int((partial & eligible).sum()),
                 eligible=int(eligible.sum()), visited=len(ids))
    for packed, rows in groups.items():
        mask = np.unpackbits(np.frombuffer(packed, dtype="u1"), count=len(models.depth)).astype(bool)
        key = mask.tobytes()
        status = "ZERO_TREE_DEPTH"
        if models.depth[mask].any():
            fit, cache = models.null(response, key)
            status = fit.status if fit.converged else fit.status or "NULL_FAILURE"
            if fit.converged and status == "OK":
                for u, p, lo, hi, error in classify(models.calls[models.reps[ids[rows]]][:, mask],
                                                          ids[rows], cache, critical, stats):
                    if error:
                        errors.append((u, response, error))
                    else:
                        hits.append((u, response, p, lo, hi))
                continue
        errors.extend((int(ids[i]), response, status) for i in rows)
    stats["incomplete_failed"] = sum(int(not (models.complete[u] and models.complete[v])) for u,v,_ in errors)
    return response, start, stats, hits, errors


def scan(db, pool, args, work, count, threshold):
    from .locus_models import bounded_job
    db.executescript("""
        CREATE TABLE IF NOT EXISTS bounded_done(v INTEGER, start INTEGER, stats TEXT,
            PRIMARY KEY(v,start)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS bounded_hits(u INTEGER,v INTEGER,p REAL,lo REAL,hi REAL,
            PRIMARY KEY(v,u)) WITHOUT ROWID;
    """)
    critical = threshold, float(chdtri(1, threshold))
    total = Counter()
    for stats, in db.execute("SELECT stats FROM bounded_done"):
        total.update(json.loads(stats))

    def jobs():
        order = np.load(work/"sorted_patterns.npy", mmap_mode="r")
        width = min(4096, max(64, 8_000_000//np.load(work/"calls.npy", mmap_mode="r").shape[1]))
        width -= width % BUCKET
        starts = np.arange(0, count, width)
        minimum = np.minimum.reduceat(order, starts)
        for v in range(1, count):
            done = {s for s, in db.execute("SELECT start FROM bounded_done WHERE v=?", (v,))}
            for i in starts[minimum < v].tolist():
                if i not in done:
                    yield v, i, min(count, i+width), args.min_cell_count, critical

    results = bounded_map(pool, bounded_job, jobs(), args.threads, ordered=False)
    for block in batches(results, 16):
        before = total["visited"]
        with db:
            for v, start, stats, hits, errors in block:
                db.executemany("INSERT INTO bounded_hits VALUES(?,?,?,?,?)", hits)
                db.executemany("INSERT INTO failures VALUES(?,?,?)", errors)
                db.execute("INSERT INTO bounded_done VALUES(?,?,?)", (v, start, json.dumps(stats)))
                total.update(stats)
        if total["visited"]//1_000_000 != before//1_000_000:
            print(f"[bounded] {total['visited']:,} visited, {total['eligible']:,} eligible", flush=True)
    if total["visited"] != count*(count-1)//2:
        raise RuntimeError("Incomplete bounded pair coverage")
    write_gzip(args.out/"score_failures.tsv.gz", ["predictor_pattern", "response_pattern", "status"],
               db.execute("SELECT u,v,status FROM failures ORDER BY v,u"))
    return dict(complete_search="bounded", complete_unqueried=0, search_counts=dict(total),
                **{k: total[k] for k in ("incomplete_pairs", "incomplete_eligible", "incomplete_failed")})
