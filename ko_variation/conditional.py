"""Conditional, inter-locus association tests for DBG cleaner products."""
from collections import Counter, defaultdict
from contextlib import closing
import hashlib
import json
from math import comb
import sqlite3
from time import perf_counter, perf_counter_ns

import numpy as np
import scipy
from scipy.special import chdtri
from threadpoolctl import threadpool_limits

from . import cleaner, glmm, profiles
from .bounded_loci import VarianceBound, refine_negative, row_counts
from .conditional_nulls import CACHE_BYTES, ConditionalNulls
from .dataset import fingerprints, output_dir, read_json
from .discovery_execution import bounded_map, process_pool
from .discovery_store import atomic_json, digest, write_gzip
from .kinship import build_tree_covariance

HEADER = ("test_id component response_locus response_kind response predictor_locus "
          "predictor_kind predictor n n00 n01 n10 n11 status p_score beta_score "
          "minimum_gap_bp placed_samples positive_samples distance effect_status beta").split()


def family_size(groups):
    counts = Counter(f.locus for _, labels in groups for f in labels)
    return comb(counts.total(), 2) - sum(comb(n, 2) for n in counts.values())


def component(y, x):
    return "".join("C" if f.kind == "carriage" else "V"
                   for f in sorted((y, x)))


class PackedCalls:
    """Tile the exact four-cell check using disjoint observed zero and one sets."""

    def __init__(self, groups, width, minimum):
        self.bits = np.empty((len(groups), 2, width), dtype="u1")
        for i, (pattern, _) in enumerate(groups):
            for state, bits in enumerate((pattern.mask ^ pattern.bits, pattern.bits)):
                self.bits[i, state] = np.frombuffer(bits.to_bytes(width, "little"), dtype="u1")
        # Each state must support two cells. This cannot remove an eligible pair.
        self.active = np.flatnonzero((row_counts(self.bits[:, 0]) >= 2*minimum) &
                                     (row_counts(self.bits[:, 1]) >= 2*minimum))
        self.minimum = minimum

    def passing(self, i, stats):
        end = self.active.searchsorted(i)
        if end == len(self.active) or self.active[end] != i:
            stats["candidate_visits"] = 0
            return
        stats["candidate_visits"] = int(end)
        for start in range(0, end, 4096):
            ids = self.active[start:min(start+4096, end)]
            x = self.bits[ids]
            counts = np.column_stack([row_counts(y & x[:, state])
                                      for y in self.bits[i] for state in (0, 1)])
            for k in np.flatnonzero(counts.min(axis=1) >= self.minimum):
                yield int(ids[k]), tuple(counts[k].tolist())


def scalar_passing(groups, i, minimum):
    y = groups[i][0]
    for j in range(i):
        x = groups[j][0]
        mask = y.mask & x.mask
        u, v = y.bits & mask, x.bits & mask
        both = (u & v).bit_count()
        ny, nx = u.bit_count(), v.bit_count()
        cells = (mask.bit_count()-ny-nx+both, nx-both, ny-both, both)
        if min(cells) >= minimum:
            yield j, cells


def candidates(groups, i, minimum, bounded, stats, calls=None):
    """Only retain eligible predictors for this response, grouped by actual subset."""
    y, responses = groups[i]
    counts = Counter(f.locus for f in responses)
    jobs = defaultdict(lambda: defaultdict(list))
    passing = calls.passing(i, stats) if calls is not None else scalar_passing(groups, i, minimum)
    for j, cells in passing:
        x, predictors = groups[j]
        if len(counts) == 1 and all(f.locus in counts for f in predictors):
            continue
        mask = y.mask & x.mask
        v = x.bits & mask
        stats["eligible_labels"] += sum(len(responses)-counts[b.locus] for b in predictors)
        jobs[mask][v, None if bounded else j].append((j, cells))
    return jobs


def expand(test, score, labels, pairs, groups, spans, positive, cutoff, y, x, nulls, mask, stats):
    """Check physical evidence per label. Identical designs share one signed refit."""
    effect = None
    for j, cells in pairs:
        for a in labels:
            for b in groups[j][1]:
                if a.locus == b.locus:
                    continue
                row = [test, component(a, b), *a, *b, len(y), *cells, score.status]
                if score.status != "OK":
                    stats["failed_labels"] += 1
                    yield row + [None]*(len(HEADER)-len(row))
                    continue
                started = perf_counter_ns()
                evidence = cleaner.distance(spans, a.locus, b.locus,
                                            positive, cutoff)
                stats["distance_ns"] += perf_counter_ns()-started
                stats[evidence[-1]] += 1
                status, beta = "not_requested", None
                if evidence[-1] == "distal":
                    if effect is None:
                        started = perf_counter_ns()
                        sub, eigen = nulls.effect_inputs(mask, stats)
                        effect, _ = glmm.fit_logistic_mixed(
                            y, sub, covariates=x[:, None], kinship_eigensystem=eigen)
                        stats["effect_fits"] += 1
                        stats["effect_ns"] += perf_counter_ns()-started
                    status = effect.status
                    if effect.converged:
                        beta = float(effect.beta[-1])
                    else:
                        stats["failed_effect_labels"] += 1
                yield row + [float(score.p_score), float(score.beta_score), *evidence, status, beta]


def make_scorer(groups, nulls, minimum, threshold):
    """Build once per process. Each task owns a whole response and all its masks."""
    bounded = nulls.bounded
    n = nulls.n
    width = (n+7)//8
    cutoff = chdtri(1, threshold)
    calls = PackedCalls(groups, width, minimum) if bounded else None

    def packed(bits):
        return bits.to_bytes(width, "little")

    def response(i):
        stats, hits = Counter(), []
        pattern = groups[i][0]
        started = perf_counter_ns()
        jobs = candidates(groups, i, minimum, bounded, stats, calls)
        stats["eligibility_ns"] = perf_counter_ns()-started
        for mask, predictors in jobs.items():
            ybits = pattern.bits & mask
            indices, _, fit, cache = nulls.get(i, mask, ybits, stats)
            started = perf_counter_ns()
            bound = VarianceBound(cache) if bounded and fit.converged else None
            keys = list(predictors)
            for start in range(0, len(keys), 256):
                block = keys[start:start+256]
                raw = np.frombuffer(b"".join(packed(v) for v, _ in block), dtype="u1")
                block_bits = np.unpackbits(raw.reshape(len(block), width), axis=1, count=n, bitorder="little")
                X = np.ascontiguousarray(block_bits[:, indices])
                if bound:
                    keep = ~bound.reject(X, cutoff)
                    stats["rejected_by_bound"] += int((~keep).sum())
                    block = [k for k, ok in zip(block, keep) if ok]
                    X = X[keep]
                    if refine_negative(X, cache, cutoff, stats):
                        stats["refinement_rejected"] += len(block)
                        stats["rejected_by_bound"] += len(block)
                        continue
                if not block:
                    continue
                if fit.converged:
                    scores = glmm.score_predictor_block(X.T, cache, compute_spa_adjustment=False)
                    stats["exact_scores"] += len(scores)
                else:
                    scores = [glmm.ScoreResult(status=fit.status)] * len(block)
                for key, score in zip(block, scores):
                    if score.status == "OK" and score.p_score > threshold:
                        continue
                    v = key[0]
                    test = hashlib.sha256(packed(mask)+packed(ybits)+packed(v)).hexdigest()
                    hits.append((test, score, predictors[key], mask, v))
            stats["score_ns"] += perf_counter_ns()-started
        if stats["null_fits"] + stats["null_cache_hits"] != len(jobs):
            raise RuntimeError("Expected one null lookup per eligible joint sample subset")
        return i, stats, hits

    return response


def init_worker(groups, K, samples, newick, bounded, minimum, threshold, workers):
    global _score_response
    threadpool_limits(limits=1)
    nulls = ConditionalNulls(K, samples, None, bounded, newick=newick, cache_bytes=CACHE_BYTES // workers)
    _score_response = make_scorer(groups, nulls, minimum, threshold)


def score_response(i):
    return _score_response(i)


def score_pending(args, groups, nulls, threshold, done):
    pending = (i for i in range(len(groups)) if i not in done)
    workers = min(args.threads, len(groups) - len(done))
    if not workers:
        return
    if workers == 1:
        yield from map(make_scorer(groups, nulls, args.min_cell_count, threshold), pending)
        return
    init = (groups, nulls.K, nulls.samples, nulls.newick, nulls.bounded,
            args.min_cell_count, threshold, workers)
    with process_pool(workers, init_worker, init) as pool:
        yield from bounded_map(pool, score_response, pending, workers, ordered=False)


def analyse(args, groups, spans, nulls, threshold, db):
    if not nulls.bounded:
        groups = [(p, [label]) for p, labels in groups for label in labels]
    db.execute("CREATE TABLE IF NOT EXISTS done (i INTEGER PRIMARY KEY, stats TEXT, hits TEXT)")
    done = {i for i, in db.execute("SELECT i FROM done")}
    if any(i < 0 or i >= len(groups) for i in done):
        raise ValueError("Checkpoint contains an invalid response index")
    print(f"[conditional] {len(done):,}/{len(groups):,} responses already committed, "
          f"{len(groups)-len(done):,} pending", flush=True)
    # Only the parent keeps the large placement dictionary, refits rare distal
    # hits and commits each complete response. Original orientation matters here.
    for i, stats, hits in score_pending(args, groups, nulls, threshold, done):
        pattern, labels = groups[i]
        rows = []
        for test, score, pairs, mask, v in hits:
            indices = np.flatnonzero(nulls.vector(mask))
            y = nulls.vector(pattern.bits)[indices]
            x = nulls.vector(v)[indices]
            rows.extend(expand(test, score, labels, pairs, groups, spans, pattern.bits & v,
                               args.distal_bp, y, x, nulls, mask, stats))
        with db:
            db.execute("INSERT INTO done VALUES (?,?,?)",
                       (i, json.dumps(stats), json.dumps(rows, allow_nan=False)))
        done.add(i)
        if len(done) % 100 == 0:
            print(f"[conditional] {len(done)}/{len(groups)} responses", flush=True)

    stats = Counter()
    for i, data in db.execute("SELECT i, stats FROM done"):
        # Older checkpoints visited every preceding predictor. Worker timings
        # and subset cache counters stay in SQLite for --progress.
        record = json.loads(data)
        record.setdefault("candidate_visits", i)
        stats.update({k: v for k, v in record.items() if not k.endswith("_ns")
                      and k not in ("subset_hits", "subset_builds")})

    significant = set()
    status = HEADER.index("status")

    def export():
        for data, in db.execute("SELECT hits FROM done ORDER BY i"):
            for row in json.loads(data):
                if row[status] == "OK":
                    significant.add(row[0])
                yield row

    write_gzip(args.out/"conditional.tsv.gz", HEADER, export())
    stats["significant_tests"] = len(significant)
    return stats


def export_features(path, groups, families, analysis):
    header = ["family", "locus", "kind", "feature", "pattern"]
    if analysis is not None:
        header += ["n_callable", "n_positive", "sites", "source_alleles"]

    def rows():
        for i, (pattern, labels) in enumerate(groups):
            for f in labels:
                row = [families[f.locus], *f, i]
                if analysis is not None:
                    row.extend((pattern.mask.bit_count(), pattern.bits.bit_count()))
                    row.extend(("", "") if f.kind == "carriage" else analysis.sources[f.name])
                yield row

    write_gzip(path, header, sorted(rows()))


def reset_profiles(out, previous, backend, revision):
    """Called under the calculation lock after validating inputs and tree."""
    if (out.is_symlink() or (out/"conditional_identity.json").is_symlink() or
            previous.get("settings", {}).get("features") != "profiles"):
        raise ValueError("Only an existing Option C calculation can be replaced")
    if previous.get("revision") != revision:
        raise ValueError("Choose a separate output directory when changing the tested feature set")
    if previous["settings"].get("null_backend", "dense") != backend:
        raise ValueError("Choose a separate output directory when changing null backend")
    names = ["conditional_summary.json", "conditional.tsv.gz", "conditional_features.tsv.gz"]
    names += [name+".partial" for name in names]
    names += ["conditional.sqlite"+suffix for suffix in ("", "-journal", "-shm", "-wal")]
    for name in names:
        (out/name).unlink(missing_ok=True)


def completed_profiles(out, identity):
    summary = out/"conditional_summary.json"
    if not summary.is_file():
        return False
    with output_dir(out, "conditional", identity, resume=True):
        info = read_json(summary)
        exports = (("conditional.tsv.gz", "associations_digest"),
                   ("conditional_features.tsv.gz", "features_digest"))
        return (info.get("features") == "profiles" and
                info.get("dataset") == identity["dataset"]["graph.json"] and
                all((out/name).is_file() and digest(out/name) == info.get(key)
                    for name, key in exports))


def run(args):
    started = perf_counter()
    fresh = vars(args).pop("fresh", False)
    if args.min_cell_count < 1:
        raise ValueError("Conditional tests require a positive four-cell minimum")
    if (args.masked_calls or args.search == "hierarchy" or args.memory_gb is not None or
            args.effect_backend != "dense" or
            args.bonferroni_tests is not None):
        raise ValueError("DBG cleaner requires intrinsic masks, dense effects, automatic family size "
                         "and exhaustive or bounded search without --memory-gb")
    analysis = profiles.select(args.input, vars(args).pop("features", None))
    # Resolve after auto-detecting profiles, before recording checkpoint settings.
    args.null_backend = args.null_backend or ("tree" if analysis is not None else "dense")
    if fresh and analysis is None:
        raise ValueError("--fresh requires DBG cleaner profiles")
    graph = None
    if analysis is None:
        graph = read_json(args.input/"graph.json")
        inputs = cleaner.inputs(args.input, graph)
    else:
        inputs = profiles.input_hashes(args.input)
    settings = {k: v for k, v in vars(args).items() if k not in
                ("input", "out", "tree", "resume", "threads")}
    revision = 1
    if analysis is not None:
        revision = profiles.revision(inputs, analysis.include_snps)
        settings["features"] = "profiles"
    identity = dict(revision=revision, dataset=inputs, tree=digest(args.tree), settings=settings,
                    numpy=np.__version__, scipy=scipy.__version__,
                    code=fingerprints("cleaner", "conditional", "conditional_nulls", "profiles",
                                      "glmm", "kinship", "bounded_loci"))
    if args.null_backend == "tree":
        from .tree_null import numba
        if numba is None:
            raise ValueError("Tree nulls need Numba. Install with python -m pip install -e .")
        identity["numba"] = numba.__version__
        identity["code"].update(fingerprints("tree_null"))
    if args.resume and analysis is not None and completed_profiles(args.out, identity):
        print("[conditional] Reusing completed profile results")
        return 0
    if graph is None:
        graph = read_json(args.input/"graph.json")
    regional = inputs.get("regional")
    if regional or "species_map" in graph:
        if not regional or graph.get("species_map", {}).get("id") != regional["map_id"]:
            raise ValueError("Expected matching PPanGGOLiN graph, carriage and analysis from the all stage")
        print(f"[conditional] PPanGGOLiN map {regional['map_id']} · masked regional carriage", flush=True)
    samples, groups, spans = cleaner.load(args.input, args.min_maf, graph, analysis=analysis)
    families = {key: info["family"] for key, info in graph["loci"].items()}
    markers = len(graph.get("markers", {}))
    del graph
    counts = Counter(f.kind for _, labels in groups for f in labels)
    kinds = ("carriage", "allele", "marker")
    if analysis is not None:
        kinds = ("carriage", "snp", "profile") if analysis.include_snps else ("carriage", "profile")
    print(f"[conditional] {args.null_backend} nulls, dense effects, up to {args.threads} processes", flush=True)
    print("[conditional] retained " + ", ".join(f"{counts[k]:,} {k}" for k in kinds), flush=True)
    bounded = args.search == "bounded"
    if args.null_backend == "tree":
        nulls = ConditionalNulls(None, samples, args.tree, bounded)
    else:
        tree = build_tree_covariance(args.tree, samples)
        if tree.details["n_tree_tips"] != len(samples):
            raise ValueError("Tree tips must match graph samples exactly")
        nulls = ConditionalNulls(tree.K, samples, None, bounded)
    family = family_size(groups)
    threshold = args.alpha/max(1, family)
    if analysis is not None:
        print(f"[conditional] {len(groups):,} unique patterns, {family:,} cross-locus label pairs "
              f"for Bonferroni correction", flush=True)
    reset = (lambda out, old: reset_profiles(out, old, args.null_backend, revision)) if fresh else None
    with output_dir(args.out, "conditional", identity, args.resume, reset=reset), threadpool_limits(limits=1):
        with closing(sqlite3.connect(args.out/"conditional.sqlite")) as db:
            stats = analyse(args, groups, spans, nulls, threshold, db)
        features = args.out/"conditional_features.tsv.gz"
        export_features(features, groups, families, analysis)
        summary = dict(stats, samples=len(samples), retained_patterns=len(groups),
                       marker_catalogue_size=markers, retained_by_kind=dict(counts),
                       features_digest=digest(features), dataset=inputs["graph.json"],
                       associations_digest=digest(args.out/"conditional.tsv.gz"),
                       distal_bp=args.distal_bp,
                       retained_labels=sum(len(labels) for _, labels in groups),
                       bonferroni_tests=family, threshold=threshold if family else None,
                       elapsed_seconds=perf_counter()-started)
        if analysis is not None:
            summary.update(features="profiles", include_snps=analysis.include_snps,
                           cleaner_maf=analysis.settings["maf"],
                           cleaner_min_call_rate=analysis.settings["min_call_rate"],
                           retained_sites=analysis.settings["counts"]["retained_sites"])
        if regional:
            summary["regional"] = regional
        atomic_json(args.out/"conditional_summary.json", summary)
        print("[conditional]", json.dumps(summary))
    return 0
