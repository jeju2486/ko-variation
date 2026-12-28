"""Response-wise bounded discovery with a reusable hierarchy of predictor patterns."""
from collections import Counter, defaultdict
import json
from math import comb
from time import perf_counter_ns as clock

import numpy as np
from scipy.special import chdtrc, chdtri

from . import glmm
from .discovery_execution import bounded_map
from .discovery_store import write_gzip
from .local_fit import Projection, centre, sparse_updates
from .locus_index import POPCOUNT, pattern_order

LEAF = 32
MAX_UNION = 32
REFINEMENT_RANKS = (8, 32, 128)


def prepare(folder, work, indexed=True, minimum=0, *, binary=False):
    ids = np.load(work/"patterns.npy")
    calls = np.load(work/"calls.npy", mmap_mode="r")
    reps = np.load(work/"representatives.npy")
    if binary:
        # Tool 1 sorts by mask first and can retain multiple copies of a binary row.
        width = (calls.shape[1]+7)//8
        bits = np.memmap(folder/"presence.bin", "u1", "r", shape=(len(ids), width))
        order = bits[reps].view(f"V{width}").ravel().argsort(kind="stable")
    else:
        loci = np.load(folder/"similar_loci.npy") if indexed else pattern_order(folder, calls.shape)
        order = ids[loci]
        order = order[order >= 0]
    if not np.array_equal(np.sort(order), np.arange(len(reps))):
        raise ValueError("Similarity index does not cover all retained patterns")
    # Effect estimation needs the full order, including IDs excluded from traversal.
    np.save(work/"sorted_patterns.npy", order)
    if minimum is None:
        return

    packed = np.lib.format.open_memmap(work/"binary.npy", "w+", dtype="u1",
                                      shape=(len(order), 2, (calls.shape[1]+7)//8))
    active = np.ones(len(order), dtype=bool)
    for start in range(0, len(reps), 4096):
        block = calls[reps[start:start+4096]]
        rows = slice(start, start+len(block))
        for state in (0, 1):
            matches = block == state
            packed[rows, state] = np.packbits(matches, axis=1)
            # Each margin must supply two cells. Intersecting masks can only reduce it.
            active[rows] &= matches.sum(1) >= 2*minimum
    np.save(work/"active.npy", np.flatnonzero(active))
    return build_tree(work, packed, order[active[order]])


def build_tree(work, packed, order):
    """Split in similarity order. Store sorted IDs for cheap lower-ID prefix counts."""
    nodes, members, roots, small = [], [], [], []
    offset = 0

    def build(group):
        nonlocal offset
        # A real midpoint pattern is sufficient. A poor anchor only loosens the bound.
        anchor = group[len(group)//2]
        radius = POPCOUNT[packed[group, 1] ^ packed[anchor, 1]].sum(1).max()
        start = offset
        members.append(np.sort(group))
        offset += len(group)
        left = right = -1
        if len(group) >= 2*LEAF:
            mid = len(group)//2
            left, right = build(group[:mid]), build(group[mid:])
        nodes.append((start, start+len(group), anchor, radius, left, right))
        return len(nodes)-1

    # Equal missingness masks are consecutive in the existing packed ordering.
    masks = packed[order, 0] | packed[order, 1]
    cuts = np.flatnonzero(np.any(masks[1:] != masks[:-1], axis=1)) + 1
    for group in np.split(order, cuts):
        if len(group) < LEAF:
            small.append(group)
        else:
            roots.append(build(group))
    del build  # Release the recursive closure and its mapped input before checkpointing.
    np.save(work/"nodes.npy", np.asarray(nodes, dtype=np.int64).reshape(-1, 6))
    np.save(work/"members.npy", np.concatenate(members) if members else order[:0])
    np.save(work/"roots.npy", np.asarray(roots, dtype=np.int64))
    np.save(work/"small.npy", np.sort(np.concatenate(small)) if small else order[:0])
    sizes = np.diff(np.r_[0, cuts, len(order)]) if len(order) else np.array([])
    return dict(active_patterns=len(order), distinct_masks=len(sizes),
                singleton_masks=int((sizes == 1).sum()),
                median_patterns_per_mask=float(np.median(sizes)) if len(sizes) else None)


def row_counts(packed):
    """Count set bits in byte-aligned rows, including partial final words."""
    if not hasattr(np, "bitwise_count"):
        return POPCOUNT[packed].sum(axis=1, dtype=np.int64)
    end = packed.shape[1] // 8 * 8
    counts = np.bitwise_count(packed[:, :end].view("u8")).sum(axis=1, dtype=np.int64)
    if end < packed.shape[1]:
        counts += np.bitwise_count(packed[:, end:]).sum(axis=1, dtype=np.int64)
    return counts


def binary_eligibility(bits, counts, n, response, ids, minimum):
    """One intersection gives all four cells when every sample is observed."""
    a, b = counts[ids], counts[response]
    both = row_counts(bits[ids, 1] & bits[response, 1])
    return ((both >= minimum) & (a-both >= minimum) & (b-both >= minimum)
            & (n-a-b+both >= minimum) & (n >= 4))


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


class VarianceBound:
    """Conservative rejection for binary predictors and an intercept-only null."""

    def __init__(self, cache):
        weights = cache["weights"]
        self.moments = np.column_stack((cache["y"]-cache["mu"], weights))
        self.total = weights.sum()
        decomp = cache["decomp"]
        if hasattr(decomp, "tree"):
            # KW is nonnegative and similar to sqrt(W) K sqrt(W). Its largest
            # row sum bounds the spectral radius, using just one tree product.
            largest = decomp.tree.apply("multiply", weights[:, None]).max()
        else:
            largest = decomp.eigenvalues.max()
        self.inflation = 1. + cache["tau"] * (largest + 1e-9*max(1., largest))

    def reject(self, block, cutoff):
        # Minimise (x-c)' W (x-c) over intercepts c. Dividing by inflation
        # gives a lower bound on the corresponding mixed-model minimum V.
        u, present = (block @ self.moments).T
        lower = present * (1. - present/self.total) / self.inflation
        lower -= 1e-7 * np.maximum(1., np.abs(lower))
        upper = (np.abs(u) + 1e-7*np.maximum(1., np.abs(u)))**2
        return ((lower > 1e-6) & np.isfinite(lower) & np.isfinite(upper)
                & (upper < (cutoff - 1e-7*max(1., cutoff))*lower))


def interval(u, v, radius):
    """Outer score bounds under the same fitted null, W <= I/4 and K PSD."""
    # |delta' residual| <= k and ||delta||_Q <= sqrt(k)/2.
    root = np.sqrt(max(0., v))
    pad = np.sqrt(radius)/2
    if not np.isfinite(u+v) or root-pad <= 1e-5:
        return 0., np.inf
    return (max(0., abs(u)-radius)/(root+pad))**2, ((abs(u)+radius)/(root-pad))**2


def refine_negative(X, cache, cutoff, stats):
    """Skip a dense batch only if every score is safely below the cutoff.

    Keep the original exact batch shape for any potential hit or failure.
    This also preserves rounding of the reported exact p-values.
    """
    decomp = cache["decomp"]
    tau = cache["tau"]
    if (len(X) < 8 or X.shape[1] < 256 or tau <= 0 or hasattr(decomp, "tree")):
        return False
    stats["refinement_checked"] += len(X)
    # Same intercept projection as score_predictor_block. Dense eigh returns
    # ascending eigenvalues, so consume the largest (smallest inverse) first.
    coef = cache["M_inv"] @ (cache["Sinv_C"].T @ X.T)
    A = (X - (cache["C"] @ coef).T) * decomp.sqrt_w
    remaining = np.sum(A*A, axis=1)
    margin = 1e-7 * np.maximum(1., remaining)
    u = np.abs(X @ (cache["y"] - cache["mu"]))
    upper = (u + 1e-7*np.maximum(1., u))**2
    target = cutoff - 1e-7*max(1., cutoff)
    d = 1. / (1. + tau*decomp.eigenvalues)
    captured = np.zeros(len(X))
    ids = np.arange(len(X))
    end = len(d)
    for rank in REFINEMENT_RANKS:
        start = len(d) - rank
        stats[f"refinement_rank_{rank}"] += len(ids)
        rows = A if len(ids) == len(X) else A[ids]
        z = rows @ decomp.eigenvectors[:, start:end]
        squared = z*z
        captured[ids] += squared @ d[start:end]
        remaining[ids] -= squared.sum(axis=1)
        # Orthogonality leaves exactly the unprojected squared norm. Weight
        # it by the smallest remaining inverse weight to underestimate V.
        lower = captured[ids] + remaining[ids]*d[:start].min() - margin[ids]
        reject = ((remaining[ids] >= -margin[ids]) & np.isfinite(lower) &
                  (lower > 1e-6) & (upper[ids] < target*lower))
        ids = ids[~reject]
        if not len(ids):
            return True
        end = start
    return False


def classify(X, ids, cache, critical, stats, *, refine=False):
    """Yield (id, p, p_low, p_high, failure). Input has one common sample mask."""
    def ordinary(block, names):
        stats["direct"] += len(names)
        started = clock()
        scores = glmm.score_predictor_block(block.T, cache, compute_spa_adjustment=False)
        stats["direct_ns"] += clock()-started
        for i, result in zip(names, scores):
            if result.status != "OK":
                yield int(i), None, None, None, result.status
            elif result.p_score <= threshold:
                p = float(result.p_score)
                yield int(i), p, p, p, None

    threshold, cutoff = critical
    guard = 1e-7 * max(1., cutoff)
    if len(ids) < 4:
        stats["direct_small"] += len(ids)
        yield from ordinary(X, ids)
        return
    try:
        projection = Projection(cache)
    except ArithmeticError:
        stats["direct_projection_failure"] += len(ids)
        yield from ordinary(X, ids)
        return
    residual = cache["y"]-cache["mu"]

    a = X[centre(X)]
    qa = projection.apply(a)
    stats["anchor_projections"] += 1
    changed = X != a
    distances = np.count_nonzero(changed, axis=1)
    radius = int(distances.max())
    lo, hi = interval(a @ residual, a @ qa, radius)
    if np.isfinite(hi) and hi < cutoff-guard:
        stats["bounded_negative"] += len(X)
        return
    if lo > cutoff+guard:
        stats["bounded_positive"] += len(X)
        pmin, pmax = float(chdtrc(1, hi)), float(chdtrc(1, lo))
        for i in ids:
            yield int(i), None, pmin, pmax, None
        return
    # The kernel works on the union. A large union can hide individually close rows.
    union = int(np.count_nonzero(changed.any(axis=0)))
    stats["hamming_batches"] += 1
    stats["hamming_rows"] += len(ids)
    stats["hamming_sum"] += int(distances.sum())
    stats["hamming_union_sum"] += union
    if union > MAX_UNION:
        stats["wide_batches"] += 1
        stats["wide_rows_le_8"] += int(np.count_nonzero(distances <= 8))
        stats["wide_batches_radius_le_8"] += int(radius <= 8)
        if refine:
            started = clock()
            rejected = refine_negative(X, cache, cutoff, stats)
            stats["variance_bound_ns"] += clock()-started
            if rejected:
                stats["refinement_rejected"] += len(ids)
                stats["bounded_negative"] += len(ids)
                return
        stats["direct_wide"] += len(ids)
        yield from ordinary(X, ids)
        return
    started = clock()
    u, v = sparse_updates(projection, a, qa, residual, X)
    score = u*u / np.maximum(v, 1e-12)
    verify = ((v <= 1e-6) | ~np.isfinite(score) | (np.abs(score-cutoff) <= guard))
    stats["sparse_ns"] += clock()-started
    stats["direct_recheck"] += int(verify.sum())
    stats["incremental"] += int((~verify).sum())
    hits = (~verify) & (score > cutoff)
    for i, p in zip(ids[hits], chdtrc(1, score[hits])):
        yield int(i), float(p), float(p), float(p), None
    if verify.any():
        yield from ordinary(X[verify], ids[verify])


def timed_null(models, v, mask, stats):
    started = clock()
    result = models.null(v, mask.tobytes())
    stats["null_ns"] += clock()-started
    return result


def node_bounds(models, v, anchor, radius, y, mask, minimum, stats):
    """Return an ineligible sentinel, or a conservative score interval."""
    if len(y) < max(4, 4*minimum):
        return None
    # The smallest cell is between 0 and floor(n/4). Skip a useless anchor.
    if radius >= minimum and len(y)//4-radius < max(1, minimum):
        return 0., np.inf
    x = models.calls[models.reps[anchor], mask]
    smallest = int(np.bincount(2*x+y, minlength=4).min())
    if smallest+radius < minimum:
        return None
    # Uncertain eligibility or a failed anchor cannot decide the group.
    if smallest-radius < max(1, minimum) or not models.depth[mask].any():
        return 0., np.inf
    fit, cache = timed_null(models, v, mask, stats)
    if not fit.converged or fit.status != "OK":
        return 0., np.inf
    stats["node_anchor_scores"] += 1
    result = glmm.score_predictor_block(x, cache, compute_spa_adjustment=False)[0]
    if result.status != "OK":
        return 0., np.inf
    return interval(result.score_u, result.score_variance, radius)


def explore(models, v, root, mask, minimum, critical, stats, hits):
    """Resolve whole nodes before touching descendants. Return unresolved leaf IDs."""
    y = models.calls[models.reps[v], mask]
    cutoff = critical[1]
    guard = 1e-7 * max(1., cutoff)
    pending = []
    stack = [root]
    while stack:
        start, end, anchor, radius, left, right = models.nodes[stack.pop()]
        ids = models.members[start:end]
        # The anchor may be outside this prefix. It only supplies a bound for
        # the fixed response, never a reversed pair or an extra reported test.
        n = int(np.searchsorted(ids, v))
        if not n:
            continue
        stats["nodes_checked"] += 1
        bounds = node_bounds(models, v, anchor, radius, y, mask, minimum, stats)
        if bounds is None:
            stats["block_ineligible"] += n
            continue
        lo, hi = bounds
        if hi < cutoff-guard or lo > cutoff+guard:
            stats["block_decided"] += n
            stats["eligible"] += n
            if not mask.all():
                stats["incomplete_eligible"] += n
            if hi < cutoff-guard:
                stats["bounded_negative"] += n
            else:
                stats["bounded_positive"] += n
                pmin, pmax = float(chdtrc(1, hi)), float(chdtrc(1, lo))
                hits.extend((int(u), v, None, pmin, pmax) for u in ids[:n])
            continue
        if left < 0:
            pending.append(ids[:n])
        else:
            stack.extend((right, left))
    return pending


def evaluate(models, job):
    """One response per worker task. Process all predictors on a joint mask together."""
    started = clock()
    v, expected, minimum, critical = job
    stats, hits, errors = Counter(), [], []
    before = models.null.cache_info()
    roots, eligible = defaultdict(list), defaultdict(list)
    bits = models.binary
    counts = models.presence_counts
    observed = bits[v, 0] | bits[v, 1]
    for root in models.roots:
        start, end = models.nodes[root][:2]
        if models.members[start] >= v:
            continue
        anchor = models.nodes[root][2]
        key = ((bits[anchor, 0] | bits[anchor, 1]) & observed).tobytes()
        roots[key].append(root)

    # Short mask runs and singletons share the packed eligibility pass.
    small = models.small
    small = small[:np.searchsorted(small, v)]
    tick = clock()
    for start in range(0, len(small), 4096):
        ids = small[start:start+4096]
        if counts is not None:
            ok = binary_eligibility(bits, counts, len(models.depth), v, ids, minimum)
            if ok.any():
                eligible[observed.tobytes()].extend(ids[ok])
        else:
            ok, masks = eligibility(bits, v, ids, minimum)
            for i in np.flatnonzero(ok):
                eligible[masks[i].tobytes()].append(ids[i])
    stats["eligibility_ns"] += clock()-tick
    checked = len(small)
    joint_masks = roots.keys() | eligible.keys()
    stats["response_mask_groups"] = len(joint_masks)
    for packed in sorted(joint_masks):
        mask = np.unpackbits(np.frombuffer(packed, dtype="u1"), count=len(models.depth)).astype(bool)
        pending = []
        tick = clock()
        null_before = stats["null_ns"]
        for root in roots.get(packed, ()):
            pending.extend(explore(models, v, root, mask, minimum, critical, stats, hits))
        stats["hierarchy_ns"] += clock()-tick-(stats["null_ns"]-null_before)
        ids = eligible.get(packed, [])
        if pending:
            tick = clock()
            leaves = np.concatenate(pending)
            checked += len(leaves)
            for start in range(0, len(leaves), 4096):
                block = leaves[start:start+4096]
                if counts is not None:
                    ok = binary_eligibility(bits, counts, len(models.depth), v, block, minimum)
                else:
                    ok, _ = eligibility(bits, v, block, minimum)
                ids.extend(block[ok])
            stats["eligibility_ns"] += clock()-tick
        if not ids:
            continue
        stats["eligible"] += len(ids)
        if not mask.all():
            stats["incomplete_eligible"] += len(ids)
        if not models.depth[mask].any():
            errors.extend((int(u), v, "ZERO_TREE_DEPTH") for u in ids)
            continue
        fit, cache = timed_null(models, v, mask, stats)
        if not fit.converged or fit.status != "OK":
            errors.extend((int(u), v, fit.status or "NULL_FAILURE") for u in ids)
            continue
        tick = clock()
        ids = np.asarray(ids)
        ids = ids[np.argsort(models.rank[ids])]
        bound = VarianceBound(cache) if counts is not None else None
        for start in range(0, len(ids), 128):
            batch = ids[start:start+128]
            block = models.calls[models.reps[batch]]
            if bound is None:
                block = block[:, mask]
            else:
                begin = clock()
                rejected = bound.reject(block, critical[1])
                removed = int(rejected.sum())
                stats["variance_checked"] += len(batch)
                stats["variance_rejected"] += removed
                stats["bounded_negative"] += removed
                stats["variance_bound_ns"] += clock()-begin
                if removed == len(batch):
                    continue
                if removed:
                    block, batch = block[~rejected], batch[~rejected]
            for u, p, lo, hi, error in classify(block, batch, cache, critical, stats,
                                               refine=bound is not None):
                if error:
                    errors.append((u, v, error))
                else:
                    hits.append((u, v, p, lo, hi))
        stats["leaves_ns"] += clock()-tick
    stats["leaves_ns"] -= stats["direct_ns"] + stats["sparse_ns"] + stats["variance_bound_ns"]
    if counts is not None:
        stats["single_overlap_pairs"] = checked
    stats["grouping_ns"] = clock()-started-sum(t for k,t in stats.items() if k.endswith("_ns"))
    stats["visited"] = checked + stats["block_ineligible"] + stats["block_decided"]
    after = models.null.cache_info()
    stats["null_fits"] = after.misses - before.misses
    stats["null_cache_hits"] = after.hits - before.hits
    stats["failed_pairs"] = len(errors)
    if stats["visited"] != expected:
        raise RuntimeError(f"Incomplete bounded pair coverage for response {v}")
    stats["incomplete_failed"] = sum(int(not (models.complete[u] and models.complete[v])) for u,v,_ in errors)
    return v, stats, hits, errors


def scan(db, pool, args, work, count, threshold):
    from .locus_models import bounded_job
    db.executescript("""
        CREATE TABLE IF NOT EXISTS bounded_done(v INTEGER PRIMARY KEY, stats TEXT);
        CREATE TABLE IF NOT EXISTS bounded_hits(u INTEGER,v INTEGER,p REAL,lo REAL,hi REAL,
            PRIMARY KEY(v,u)) WITHOUT ROWID;
    """)
    critical = threshold, float(chdtri(1, threshold))
    active = np.load(work/"active.npy")
    complete = np.load(work/"complete.npy")
    excluded = comb(count, 2)-comb(len(active), 2)
    total = Counter(visited=excluded, globally_ineligible=excluded,
                    excluded_patterns=count-len(active), eligible=0,
                    incomplete_pairs=comb(count, 2)-comb(int(complete.sum()), 2))
    done = set()
    for v, stats in db.execute("SELECT v,stats FROM bounded_done"):
        done.add(v)
        total.update(json.loads(stats))
    print(f"[bounded] {len(active):,} active patterns, {excluded:,} pairs globally ineligible", flush=True)
    jobs = ((int(v), i, args.min_cell_count, critical) for i, v in enumerate(active) if i and v not in done)
    for v, stats, hits, errors in bounded_map(pool, bounded_job, jobs, args.threads, ordered=False):
        before = total["visited"]
        with db:
            db.executemany("INSERT INTO bounded_hits VALUES(?,?,?,?,?)", hits)
            db.executemany("INSERT INTO failures VALUES(?,?,?)", errors)
            db.execute("INSERT INTO bounded_done VALUES(?,?)", (v, json.dumps(stats)))
        total.update(stats)
        if total["visited"]//1_000_000 != before//1_000_000:
            print(f"[bounded] {total['visited']:,} accounted for, {total['eligible']:,} eligible", flush=True)
    if total["visited"] != comb(count, 2):
        raise RuntimeError("Incomplete bounded pair coverage")
    total["individual_pairs"] = total["direct"] + total["incremental"]
    total["score_bound_pairs"] = total["bounded_negative"] + total["bounded_positive"]
    total["ineligible_pairs"] = total["visited"] - total["eligible"]
    total["unscored_failures"] = total["eligible"] - total["individual_pairs"] - total["score_bound_pairs"]
    if not 0 <= total["unscored_failures"] <= total["failed_pairs"]:
        raise RuntimeError("Inconsistent bounded decision counts")
    lookups = total["null_cache_hits"] + total["null_fits"]
    rates = dict(individual=total["individual_pairs"]/total["visited"],
                 score_bound=total["score_bound_pairs"]/total["visited"],
                 ineligible=total["ineligible_pairs"]/total["visited"],
                 null_cache_hit=total["null_cache_hits"]/lookups if lookups else None)
    write_gzip(args.out/"score_failures.tsv.gz", ["predictor_pattern", "response_pattern", "status"],
               db.execute("SELECT u,v,status FROM failures ORDER BY v,u"))
    return dict(complete_search="bounded", complete_unqueried=0, search_rates=rates,
                **profile(total),
                **{k: total[k] for k in ("incomplete_pairs", "incomplete_eligible", "incomplete_failed")})


def profile(total):
    """Summarise committed response jobs, including those recovered on resume."""
    seconds = {key: total[key+"_ns"]/1e9 for key in
               ("null", "eligibility", "hierarchy", "variance_bound", "leaves", "direct", "sparse", "grouping")}
    rows, batches = total["hamming_rows"], total["hamming_batches"]
    hamming = dict(rows=rows, batches=batches, union_limit=MAX_UNION,
                   mean_individual=total["hamming_sum"]/rows if rows else None,
                   mean_union=total["hamming_union_sum"]/batches if batches else None,
                   wide_batches=total["wide_batches"],
                   wide_rows=total["direct_wide"] + total["refinement_rejected"],
                   wide_rows_le_8=total["wide_rows_le_8"],
                   wide_batches_radius_le_8=total["wide_batches_radius_le_8"])
    counts = {k:v for k,v in total.items() if not k.endswith("_ns") and not k.startswith(("hamming_", "wide_"))}
    return dict(search_counts=counts, search_worker_seconds=seconds, hamming=hamming)
