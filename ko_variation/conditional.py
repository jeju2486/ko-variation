"""Conditional, inter-locus association tests for DBG cleaner products."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from functools import lru_cache
import hashlib
import json
from math import comb
import sqlite3
from time import perf_counter

import numpy as np
import scipy
from scipy.special import chdtri
from threadpoolctl import threadpool_limits

from . import cleaner, glmm, profiles
from .bounded_loci import VarianceBound
from .dataset import fingerprints, output_dir, read_json
from .discovery_execution import bounded_map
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


def candidates(groups, i, minimum, bounded, stats):
    """Only retain eligible predictors for this response, grouped by actual subset."""
    y, responses = groups[i]
    counts = Counter(f.locus for f in responses)
    jobs = defaultdict(lambda: defaultdict(list))
    for j in range(i):
        x, predictors = groups[j]
        if len(counts) == 1 and all(f.locus in counts for f in predictors):
            continue
        mask = y.mask & x.mask
        n = mask.bit_count()
        if n < max(4, 4*minimum):
            continue
        u, v = y.bits & mask, x.bits & mask
        both = (u & v).bit_count()
        ny, nx = u.bit_count(), v.bit_count()
        cells = (n-ny-nx+both, nx-both, ny-both, both)
        if min(cells) < minimum or min(ny, nx, n-ny, n-nx) == 0:
            continue
        stats["eligible_labels"] += sum(len(responses)-counts[b.locus] for b in predictors)
        jobs[mask][v, None if bounded else j].append((j, cells))
    return jobs


def expand(test, score, labels, pairs, groups, spans, positive, cutoff, y, x, sub, eigen, stats):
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
                evidence = cleaner.distance(spans, a.locus, b.locus,
                                            positive, cutoff)
                stats[evidence[-1]] += 1
                status, beta = "not_requested", None
                if evidence[-1] == "distal":
                    if effect is None:
                        effect, _ = glmm.fit_logistic_mixed(
                            y, sub, covariates=x[:, None], kinship_eigensystem=eigen)
                        stats["effect_fits"] += 1
                    status = effect.status
                    if effect.converged:
                        beta = float(effect.beta[-1])
                    else:
                        stats["failed_effect_labels"] += 1
                yield row + [float(score.p_score), float(score.beta_score), *evidence, status, beta]


def analyse(args, groups, spans, K, threshold, db):
    bounded = args.search == "bounded"
    if not bounded:
        groups = [(p, [label]) for p, labels in groups for label in labels]
    n = len(K)
    width = (n+7)//8
    cutoff = chdtri(1, threshold)

    def packed(bits):
        return bits.to_bytes(width, "little")

    def vector(bits):
        return np.unpackbits(np.frombuffer(packed(bits), dtype="u1"), count=n, bitorder="little")

    @lru_cache(maxsize=2)
    def geometry(mask):
        indices = np.flatnonzero(vector(mask))
        sub = K[np.ix_(indices, indices)]
        scale = sub.diagonal().mean()
        if scale <= 0:
            raise ValueError("Zero tree covariance on a callable subset")
        sub /= scale
        return indices, sub, glmm.prepare_kinship_eigensystem(sub)

    def response(i):
        stats, rows = Counter(), []
        pattern, labels = groups[i]
        jobs = candidates(groups, i, args.min_cell_count, bounded, stats)
        for mask, predictors in jobs.items():
            indices, sub, eigen = geometry(mask)
            ybits = pattern.bits & mask
            y = vector(ybits)[indices]
            fit, cache = glmm.fit_null_glmm(i, y, sub, kinship_eigensystem=eigen)
            stats["null_fits"] += 1
            bound = VarianceBound(cache) if bounded and fit.converged else None
            keys = list(predictors)
            for start in range(0, len(keys), 256):
                block = keys[start:start+256]
                X = np.stack([vector(v)[indices] for v, _ in block])
                if bound:
                    keep = ~bound.reject(X, cutoff)
                    stats["rejected_by_bound"] += int((~keep).sum())
                    block = [k for k, ok in zip(block, keep) if ok]
                    X = X[keep]
                if not block:
                    continue
                if fit.converged:
                    scores = glmm.score_predictor_block(X.T, cache, compute_spa_adjustment=False)
                    stats["exact_scores"] += len(scores)
                else:
                    scores = [glmm.ScoreResult(status=fit.status)] * len(block)
                for key, x, score in zip(block, X, scores):
                    if score.status == "OK" and score.p_score > threshold:
                        continue
                    v = key[0]
                    test = hashlib.sha256(packed(mask)+packed(ybits)+packed(v)).hexdigest()
                    rows.extend(expand(test, score, labels, predictors[key], groups, spans,
                                       ybits & v, args.distal_bp, y, x, sub, eigen, stats))
        return i, json.dumps(stats), json.dumps(rows, allow_nan=False)

    db.execute("CREATE TABLE IF NOT EXISTS done (i INTEGER PRIMARY KEY, stats TEXT, hits TEXT)")
    done = {i for i, in db.execute("SELECT i FROM done")}
    pending = (i for i in range(len(groups)) if i not in done)
    with ThreadPoolExecutor(args.threads) as pool:
        for result in bounded_map(pool, response, pending, args.threads, ordered=False):
            with db:
                db.execute("INSERT INTO done VALUES (?,?,?)", result)
            done.add(result[0])
            if len(done) % 100 == 0:
                print(f"[conditional] {len(done)}/{len(groups)} responses", flush=True)

    stats = Counter()
    for data, in db.execute("SELECT stats FROM done"):
        stats.update(json.loads(data))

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


def reset_profiles(out, previous):
    """Called under the calculation lock after validating inputs and tree."""
    if (out.is_symlink() or (out/"conditional_identity.json").is_symlink() or
            previous.get("revision") != 2 or previous.get("settings", {}).get("features") != "profiles"):
        raise ValueError("Only an existing Option C calculation can be replaced")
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
            args.null_backend != "dense" or args.effect_backend != "dense" or
            args.bonferroni_tests is not None):
        raise ValueError("DBG cleaner requires intrinsic masks, dense fits, automatic family size "
                         "and exhaustive or bounded search without --memory-gb")
    analysis = profiles.select(args.input, vars(args).pop("features", None))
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
    if analysis is not None:
        settings["features"] = "profiles"
    identity = dict(revision=2 if analysis else 1, dataset=inputs, tree=digest(args.tree), settings=settings,
                    numpy=np.__version__, scipy=scipy.__version__,
                    code=fingerprints("cleaner", "conditional", "profiles", "glmm", "kinship", "bounded_loci"))
    if args.resume and analysis is not None and completed_profiles(args.out, identity):
        print("[conditional] Reusing completed profile results")
        return 0
    if graph is None:
        graph = read_json(args.input/"graph.json")
    samples, groups, spans = cleaner.load(args.input, args.min_maf, graph, analysis=analysis)
    families = {key: info["family"] for key, info in graph["loci"].items()}
    markers = len(graph.get("markers", {}))
    del graph
    counts = Counter(f.kind for _, labels in groups for f in labels)
    kinds = ("carriage", "snp", "profile") if analysis else ("carriage", "allele", "marker")
    print("[conditional] retained " + ", ".join(f"{counts[k]:,} {k}" for k in kinds), flush=True)
    tree = build_tree_covariance(args.tree, samples)
    if tree.details["n_tree_tips"] != len(samples):
        raise ValueError("Tree tips must match graph samples exactly")
    family = family_size(groups)
    threshold = args.alpha/max(1, family)
    reset = reset_profiles if fresh else None
    with output_dir(args.out, "conditional", identity, args.resume, reset=reset), threadpool_limits(limits=1):
        with closing(sqlite3.connect(args.out/"conditional.sqlite")) as db:
            stats = analyse(args, groups, spans, tree.K, threshold, db)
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
            summary.update(features="profiles", cleaner_maf=analysis.settings["maf"],
                           cleaner_min_call_rate=analysis.settings["min_call_rate"],
                           retained_sites=analysis.settings["counts"]["retained_sites"])
        atomic_json(args.out/"conditional_summary.json", summary)
        print("[conditional]", json.dumps(summary))
    return 0
