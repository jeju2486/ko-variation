"""Numerical reference checks for the optional accelerated locus workflow."""
from collections import Counter
import csv
import gzip
import json
import os
import sqlite3
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from scipy.special import chdtri

from ko_variation import bounded_loci as bounds, calculate, glmm, locus_index, locus_results
from ko_variation import distance_checkpoint, neighbour_effect, neighbourhood, reconstruct, visualise
from ko_variation.dataset import OCCURRENCE, SCHEMA
from ko_variation.discovery_store import atomic_json, digest, write_gzip
from ko_variation.local_fit import Projection, sparse_updates


def read(path):
    with gzip.open(path, "rt") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def synthetic():
    n = 192
    y = (np.arange(n) < n//2).astype(np.int8)
    x = y.copy()
    x[65:96] = 0
    x[96:127] = 1
    X = np.tile(x, (14, 1))
    for i in range(1, len(X)):
        X[i, i] ^= 1
    X[10:, -1] = -1
    return np.vstack([X, y])


def example(root):
    folder = root/"loci"
    folder.mkdir()
    X = synthetic()
    width, n = X.shape
    samples = [f"s{i}" for i in range(n)]
    (root/"tree").write_text("("+",".join(f"{s}:1" for s in samples)+");")
    np.packbits(X == 1, axis=1).tofile(folder/"presence.bin")
    np.packbits(X < 0, axis=1).tofile(folder/"missing.bin")
    np.save(folder/"circles.npy", [0, 0])
    np.save(folder/"lengths.npy", np.full(width, 10))
    write_gzip(folder/"samples.tsv.gz", ["sample","unchecked"], ((s,0) for s in samples))
    write_gzip(folder/"genomic_order.tsv.gz", ["rank","locus"], ((i,i) for i in range(width)))
    write_gzip(folder/"loci.tsv.gz", ["locus","family"], ((i, f"g{i}") for i in range(width)))
    u, s = np.nonzero(X == 1)
    rows = np.zeros(len(u), dtype=OCCURRENCE)
    rows["locus"], rows["sample"], rows["contig"], rows["start"], rows["evidence"] = u, s, 1, 50*u, 1
    rows.tofile(folder/"occurrences.bin")
    locus_index.build(folder, X.shape)
    atomic_json(folder/"manifest.json", dict(schema=SCHEMA, samples=samples, loci=width,
                products={p.name: digest(p) for p in folder.iterdir()}))
    return folder


class Neighbours(unittest.TestCase):
    @patch.object(distance_checkpoint, "PART_ROWS", 2)
    def test_distance_restart_and_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            out, state = Path(tmp)/"rows.gz", Path(tmp)/"progress.json"
            calls = []

            def source(skip):
                calls.append(skip)
                for i in range(skip, 6):
                    if i == 3 and not skip:
                        raise RuntimeError("interrupted")
                    yield i, None

            def write():
                return distance_checkpoint.write_distances(out, state, ["i", "gap"], source)

            with self.assertRaisesRegex(RuntimeError, "interrupted"):
                write()
            self.assertFalse(out.exists())
            part = Path(tmp)/"rows.gz.partial"
            valid = part.read_bytes()
            part.write_bytes(valid[:-1])
            with self.assertRaisesRegex(ValueError, "Truncated"):
                write()
            part.write_bytes(b"!" + valid[1:])
            with self.assertRaisesRegex(ValueError, "checksum"):
                write()
            part.write_bytes(valid + b"uncommitted tail")
            result = write()
            self.assertEqual(result, (6, digest(out)))
            self.assertEqual(write(), result)  # Restart after rename.
            self.assertEqual(calls, [0, 2])
            self.assertEqual(read(out), [{"i":str(i), "gap":""} for i in range(6)])

    def test_resume_within_expansion(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.executescript("CREATE TABLE partial_hits(u,v,p); CREATE TABLE bounded_hits(u,v,p,lo,hi);"
                         "INSERT INTO bounded_hits VALUES(0,1,NULL,0,0),(0,2,NULL,0,0);")
        def suffix(n):
            return list(locus_results.expanded(None, db, np.array([0,0,1,1,2]), n))
        all_rows = suffix(0)
        self.assertEqual(len(all_rows), 6)
        for i in range(7):
            self.assertEqual(suffix(i), all_rows[i:])
        with self.assertRaises(ValueError):
            suffix(7)

    def test_group_membership_survives_partial_resume(self):
        db = sqlite3.connect(":memory:")
        self.addCleanup(db.close)
        db.execute("CREATE TABLE effects(scope,u,v,status,PRIMARY KEY(scope,v,u))")
        order = np.random.default_rng(9).permutation(260)
        db.executemany("INSERT INTO effects VALUES(5,?,300,'PENDING')", ((i,) for i in range(259,-1,-1)))
        groups = list(calculate.neighbour_groups(db, 5, order))
        self.assertEqual([len(g) for _,g in groups], [128,128,4])
        db.executemany("UPDATE effects SET status='OK' WHERE u=?", ((u,) for u in groups[1][1]))
        self.assertEqual(list(calculate.neighbour_groups(db, 5, order)), [groups[0], groups[2]])
        db.execute("UPDATE effects SET status='OK' WHERE u=?", (groups[0][1][0],))
        with self.assertRaisesRegex(ValueError, "Partially committed"):
            list(calculate.neighbour_groups(db, 5, order))

    def test_sparse_and_bounds(self):
        rng = np.random.default_rng(23)
        n = 180
        y = rng.integers(2, size=n)
        shared = np.repeat(np.eye(30), 6, axis=0)
        K = .5*np.eye(n)+.5*shared@shared.T
        fit, cache = glmm.fit_null_glmm(0, y, K)
        self.assertTrue(fit.converged)
        cache["tau"] = .7  # Exercise non-diagonal algebra even for a zero-tau fit.
        cache["Sinv_C"] = cache["decomp"].solve(cache["C"], .7)
        cache["M_inv"] = np.linalg.inv(cache["C"].T @ cache["Sinv_C"])
        a = rng.integers(2, size=n)
        X = np.tile(a, (20,1))
        for i in range(len(X)):
            X[i, :i] ^= 1
        q = Projection(cache)
        r = y-cache["mu"]
        u, v = sparse_updates(q, a, q.apply(a), r, X)
        expected = glmm.score_predictor_block(X.T, cache, compute_spa_adjustment=False)
        np.testing.assert_allclose(u, [s.score_u for s in expected], atol=1e-9)
        np.testing.assert_allclose(v, [s.score_variance for s in expected], atol=1e-9)
        for i, row in enumerate(expected):
            lo, hi = bounds.interval(u[0], v[0], i)
            self.assertLessEqual(lo-1e-9, row.score_z**2)
            self.assertGreaterEqual(hi+1e-9, row.score_z**2)
        stats = Counter()
        for p in [.1, .01, 1e-8]:
            hits = list(bounds.classify(X, np.arange(len(X)), cache, (p, chdtri(1,p)), stats))
            self.assertEqual({h[0] for h in hits}, {i for i, s in enumerate(expected) if s.p_score <= p})
        self.assertGreater(stats["incremental"], 0)
        self.assertGreater(stats["sparse_ns"], 0)

    def test_small_individual_distances_with_wide_union(self):
        rng = np.random.default_rng(12)
        n = 160
        y = rng.integers(2, size=n)
        _, cache = glmm.fit_null_glmm(0, y, np.eye(n))
        for width in (32, 33):
            x = np.tile(rng.integers(2, size=n), (width+1,1))
            x[1:, :width] ^= np.eye(width, dtype=int)
            stats = Counter()
            with patch.object(bounds, "interval", return_value=(0.,np.inf)):
                hits = list(bounds.classify(x, np.arange(len(x)), cache, (.05,chdtri(1,.05)), stats))
            ref = glmm.score_predictor_block(x.T, cache, compute_spa_adjustment=False)
            self.assertEqual(sorted(h[0] for h in hits), [i for i,s in enumerate(ref) if s.p_score <= .05])
            h = bounds.profile(stats)["hamming"]
            self.assertEqual(h["mean_union"], width)
            self.assertAlmostEqual(h["mean_individual"], width/(width+1))
            self.assertEqual(h["wide_rows_le_8"], 34 if width==33 else 0)
            self.assertEqual(stats["direct_wide"], stats["direct"])
            self.assertEqual(stats["direct"]+stats["incremental"], len(x))

    def test_tree_projection(self):
        from ko_variation.tree_null import TreeAlgebra, TreeWeights
        with tempfile.TemporaryDirectory() as tmp:
            tree = Path(tmp)/"tree"
            tree.write_text("((a:1,b:1):1,(c:1,d:1):1);")
            algebra = TreeAlgebra.from_newick(tree,list("abcd"),engine="python")
        weights = np.array([.11,.17,.18,.16])
        decomp = TreeWeights(weights, algebra)
        tau = .8
        inv = np.linalg.inv(np.diag(1/weights)+tau*np.kron(np.eye(2), [[1,.5],[.5,1]]))
        one = inv @ np.ones((4,1))
        expected = inv - one @ one.T / one.sum()
        q = Projection({"decomp": decomp, "tau":tau, "Sinv_C":one})
        np.testing.assert_allclose(q.apply(np.arange(4)), expected@np.arange(4))
        idx = np.array([1,3])
        np.testing.assert_allclose(q.principal(idx), expected[np.ix_(idx,idx)])

    def test_positive_and_negative_bounds(self):
        X = synthetic()
        fit, cache = glmm.fit_null_glmm(0, X[-1], np.eye(X.shape[1]))
        stats = Counter()
        null = np.tile(np.arange(X.shape[1]) % 2, (8, 1))
        for i in range(1,len(null)):
            null[i, i] ^= 1
        for block in [X[:8], null]:
            critical = .05, chdtri(1, .05)
            hits = list(bounds.classify(block, np.arange(8), cache, critical, stats))
            ref = glmm.score_predictor_block(block.T, cache, compute_spa_adjustment=False)
            self.assertEqual([i for i,row in enumerate(ref) if row.p_score<=.05], [h[0] for h in hits])
            for i, _, lo, hi, _ in hits:
                self.assertLessEqual(lo, ref[i].p_score)
                self.assertGreaterEqual(hi, ref[i].p_score)
        self.assertEqual(stats["bounded_positive"], 8)
        self.assertEqual(stats["bounded_negative"], 8)

    def test_hierarchy_skips_descendants_and_reuses_mask(self):
        x, y = synthetic()[[0,-1]]
        # Two distinct predictor masks collapse to one joint mask for this response.
        block = np.tile(x, (256, 1))
        for i in range(128):
            block[i, i] ^= 1
        block[64:128] = 1-block[64:128]
        block[128:] = block[:128]
        block[128:, -1] = -1
        y[-2:] = -1
        X = np.vstack([block, y])
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            m = self.prepare_models(work, X, np.arange(len(X)), 5)
            for threshold in (.05, 1e-10, 1e-16):
                _, stats, hits, errors = bounds.evaluate(m, (256, 256, 5, (threshold, chdtri(1,threshold))))
                self.assertEqual(stats["visited"], 256)
                if threshold != 1e-10:  # The intermediate cutoff can require direct checks.
                    self.assertEqual(stats["block_decided"], 256)
                    self.assertEqual(stats["nodes_checked"], 6)  # Two roots and four children.
                self.assertEqual(stats["incomplete_eligible"], 256)
                self.assertFalse(errors)
                keep = y >= 0
                _, cache = m.null(256, keep.tobytes())
                ref = glmm.score_predictor_block(block[:,keep].T, cache, compute_spa_adjustment=False)
                self.assertEqual({h[0] for h in hits}, {i for i,s in enumerate(ref) if s.p_score<=threshold})
                self.assertEqual(m.null.cache_info().misses, 1)
            del m

    def test_cell_bound_skips_entire_node_without_null(self):
        X = np.tile(synthetic()[0], (129, 1))
        X[np.arange(128), np.arange(128)] ^= 1
        with tempfile.TemporaryDirectory() as tmp:
            m = self.prepare_models(Path(tmp), X, np.arange(len(X)), 5)
            _, stats, hits, errors = bounds.evaluate(m, (128, 128, 5, (.05, chdtri(1,.05))))
            self.assertEqual(stats["nodes_checked"], 1)
            self.assertEqual(stats["block_ineligible"], 128)
            self.assertFalse(hits or errors)
            self.assertEqual(m.null.cache_info().misses, 0)
            del m

    def prepare_models(self, work, X, order, minimum):
        from ko_variation.locus_models import Models
        for name, data in dict(calls=X, covariance=np.eye(X.shape[1]), representatives=np.arange(len(X)),
                               complete=(X>=0).all(1), patterns=np.arange(len(X)), similar_loci=order).items():
            np.save(work/(name+".npy"), data)
        bounds.prepare(work, work, minimum=minimum)
        return Models(work)

    def test_interleaved_ids_and_isolates_match_direct_scoring(self):
        rng = np.random.default_rng(57)
        X = rng.integers(2, size=(103, 97), dtype=np.int8)
        X[70:102, -3:] = -1
        X[102, -5:] = -1
        X[5] = 0
        X[5, :9] = 1  # Fails a global margin by one.
        X[11] = 0
        X[11, :10] = 1
        perm = rng.permutation(len(X))
        X = X[perm]
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            m = self.prepare_models(work, X, np.argsort(perm), 5)
            active = np.load(work/"active.npy")
            np.testing.assert_array_equal(active, np.flatnonzero(perm != 5))
            for i in (1, 24, 56, 83, 101):
                v = int(active[i])
                _, stats, hits, errors = bounds.evaluate(m, (v, i, 5, (.1, chdtri(1,.1))))
                self.assertEqual(stats["visited"], i)
                expected, failures = [], []
                for u in range(v):
                    x, y = X[[u,v]]
                    mask = (x >= 0) & (y >= 0)
                    if np.bincount(2*x[mask]+y[mask], minlength=4).min() < 5:
                        continue
                    _, cache = m.null(v, mask.tobytes())
                    result, = glmm.score_predictor_block(x[mask], cache, compute_spa_adjustment=False)
                    if result.status != "OK":
                        failures.append((u,v,result.status))
                    elif result.p_score <= .1:
                        expected.append((u,v))
                self.assertEqual(sorted(h[:2] for h in hits), expected)
                self.assertEqual(sorted(errors), failures)
            del m

    def test_packed_cells(self):
        X = np.random.default_rng(86).integers(-1, 2, (80, 53))
        binary = np.stack([np.packbits(X == i, axis=1) for i in (0,1)], axis=1)
        for minimum in (0,1,4,20):
            ok, masks = bounds.eligibility(binary, 0, np.arange(len(X)), minimum)
            joint = (X >= 0) & (X[0] >= 0)
            ref = np.minimum.reduce([((X == a) & (X[0] == b)).sum(1)
                                     for a in (0,1) for b in (0,1)])
            np.testing.assert_array_equal(ok, (ref >= minimum) & (joint.sum(1)>=4))
            if ok.any():
                np.testing.assert_array_equal(masks, np.packbits(joint, axis=1))

    def test_single_overlap_matches_four_cells(self):
        rng = np.random.default_rng(418)
        for n in (3, 4, 63, 64, 65, 80, 613):
            X = rng.integers(2, size=(77, n), dtype=np.int8)
            X[1] = 1-X[0]
            if n == 80:
                X[0] = np.repeat([0, 1], 40)
                X[1] = np.tile(np.repeat([0, 1], 20), 2)
            bits = np.stack([np.packbits(X == i, axis=1) for i in (0, 1)], axis=1)
            counts = bounds.row_counts(bits[:, 1])
            np.testing.assert_array_equal(counts, X.sum(axis=1))
            ids = rng.permutation(len(X))
            for minimum in (0, 1, 20, 21):
                expected, _ = bounds.eligibility(bits, 0, ids, minimum)
                actual = bounds.binary_eligibility(bits, counts, n, 0, ids, minimum)
                np.testing.assert_array_equal(actual, expected)

    def test_variance_rejection_matches_direct_scores(self):
        from ko_variation.tree_null import TreeAlgebra
        rng = np.random.default_rng(712)
        n = 96
        X = rng.integers(2, size=(200, n), dtype=np.int8)
        y = X[0].copy()
        X[1] = 1-y
        X[2] = 0
        groups = np.arange(n)//4
        K = .5*(np.eye(n)+(groups[:, None] == groups))
        with tempfile.TemporaryDirectory() as tmp:
            tree = Path(tmp)/"tree"
            names = [f"s{i}" for i in range(n)]
            branches = ["("+",".join(s+":1" for s in names[j:j+4])+"):1" for j in range(0,n,4)]
            tree.write_text("("+",".join(branches)+");")
            algebra = TreeAlgebra.from_newick(tree, names, engine="python")
        for engine in (None, algebra):
            _, cache = glmm.fit_null_glmm(0, y, K, tree_algebra=engine)
            if engine:
                self.assertIs(cache["decomp"].tree, engine)
            for tau in (0., .7, 5.):
                cache["tau"] = tau
                cache["Sinv_C"] = cache["decomp"].solve(cache["C"], tau) if engine is None else (
                    engine.apply("solve", cache["weights"], tau, cache["C"]))
                cache["M_inv"] = np.linalg.inv(cache["C"].T @ cache["Sinv_C"])
                bound = bounds.VarianceBound(cache)
                scores = glmm.score_predictor_block(X.T, cache, compute_spa_adjustment=False)
                for alpha in (.05, 1e-12):
                    rejected = bound.reject(X, chdtri(1, alpha))
                    self.assertTrue(rejected.any())
                    self.assertFalse(rejected[2])  # Singular predictors need ordinary status checks.
                    for i in np.flatnonzero(rejected):
                        self.assertEqual(scores[i].status, "OK")
                        self.assertGreater(scores[i].p_score, alpha)
                # A cutoff at or immediately above the exact statistic needs verification.
                critical = scores[3].score_z**2
                self.assertFalse(bound.reject(X[3:4], np.nextafter(critical, np.inf))[0])

    def test_progressive_refinement_preserves_exact_batches(self):
        rng = np.random.default_rng(712)
        n = 320
        group = np.arange(n) // 20
        K = .9*(group[:, None] == group) + .1*np.eye(n)
        y = (group % 2) ^ (rng.random(n) < .15)
        fit, cache = glmm.fit_null_glmm(0, y, K)
        self.assertTrue(fit.converged)
        self.assertGreater(cache["tau"], 0.)
        X = rng.integers(2, size=(128, n), dtype=np.int8)
        critical = (1e-12, chdtri(1, 1e-12))
        ids = np.arange(len(X))

        def check(block, skip):
            stats = Counter()
            exact = list(bounds.classify(block, ids, cache, critical, Counter()))
            actual = list(bounds.classify(block, ids, cache, critical, stats, refine=True))
            self.assertEqual(actual, exact)
            self.assertEqual(stats["direct"], 0 if skip else len(block))
            self.assertEqual(stats["refinement_rejected"], len(block) if skip else 0)
            self.assertEqual(bounds.profile(stats)["hamming"]["wide_rows"], len(block))
            return actual

        self.assertFalse(check(X, True))
        scores = glmm.score_predictor_block(X.T, cache, compute_spa_adjustment=False)
        self.assertTrue(all(s.status == "OK" and s.p_score > critical[0] for s in scores))
        edge = max(s.score_z**2 for s in scores)
        stats = Counter()
        self.assertFalse(bounds.refine_negative(X, cache, np.nextafter(edge, np.inf), stats))
        self.assertGreater(stats["refinement_rank_128"], 0)
        X[0] = y
        self.assertEqual(check(X, False)[0][0], 0)
        X[0] = 0
        self.assertEqual(check(X, False)[0][-1], "MONOMORPHIC_PREDICTOR")
        self.assertFalse(bounds.refine_negative(X[:7], cache, critical[1], Counter()))
        self.assertFalse(bounds.refine_negative(X, dict(cache, tau=0.), critical[1], Counter()))

    def test_binary_bound_accounting(self):
        rng = np.random.default_rng(409)
        X = rng.integers(2, size=(170, 160), dtype=np.int8)
        X[0] = X[-1]
        X[0, :30] ^= 1
        with tempfile.TemporaryDirectory() as tmp:
            m = self.prepare_models(Path(tmp), X, np.arange(len(X)), 5)
            _, stats, hits, errors = bounds.evaluate(m, (169, 169, 5, (1e-6, chdtri(1, 1e-6))))
            self.assertFalse(errors)
            self.assertEqual([row[0] for row in hits], [0])
            self.assertEqual(stats["single_overlap_pairs"], 169)
            self.assertEqual(stats["variance_checked"], stats["eligible"])
            self.assertGreater(stats["variance_rejected"], 0)
            self.assertEqual(stats["eligible"], sum(stats[k] for k in
                             ("bounded_negative", "bounded_positive", "incremental", "direct")))
            self.assertGreater(bounds.profile(stats)["search_worker_seconds"]["variance_bound"], 0)
            del m

    def test_extended_arms(self):
        a = ("", tuple("ABCDE"), tuple("FGHIJ"))
        b = ("", tuple("ABCKL"), tuple("FGHMN"))
        groups, labels = neighbourhood.classify({a: 4, b: 2})
        self.assertEqual(len(groups), 2)
        self.assertNotEqual(labels[a][0], labels[b][0])

    def test_local_absence(self):
        calls = np.array([[-1,-1,-1,-1],[1,1,1,1]])
        rows = np.zeros(4, dtype=OCCURRENCE)
        rows["sample"] = np.arange(4)
        rows["evidence"] = [1,1,2,1]
        rows["contig"] = [2,1,2,2]
        rows["start"] = 4
        coverage = {("A","B"): {i: (1,0,20) for i in range(3)}}
        self.assertEqual(reconstruct.local_absences(calls, [("",("A",),("B",)), neighbourhood.EMPTY],
                                                    rows, 5, coverage), 1)
        self.assertEqual(calls[0].tolist(), [0,-1,-1,-1])

    def test_gap_equivalence(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            rng = np.random.default_rng(3)
            X = rng.integers(-1,2,(25,43))
            chrom = rng.integers(0,4,X.shape)
            chrom[X != 1] = 0
            skipped = np.arange(X.shape[1])%11 == 0
            chrom[:,skipped] = 0
            pos = rng.integers(0,100,X.shape)
            np.save(folder/"placed_contig.npy", chrom)
            np.save(folder/"placed_start.npy", pos)
            for name, bits in [("placed",chrom>0),("presence",X==1),("missing",X<0)]:
                np.packbits(bits,axis=1).tofile(folder/(name+".bin"))
            chrom[chrom == 0] = -1
            chrom[:,skipped] = -2
            sizes, circles = rng.integers(1,40,len(X)), np.array([0,100,0,100])
            u, v = np.triu_indices(len(X),1)
            fast = list(locus_index.indexed_gaps(folder,X.shape,sizes,circles,skipped)(u,v))
            reference = list(locus_results.evidence(X,chrom,pos,sizes,circles,u,v,10))
            self.assertEqual([r[:-1] for r in fast], [r[1:] for r in reference])
            inferred = (((X[u]==1)&(chrom[u]<0))|((X[v]==1)&(chrom[v]<0))).sum(1)
            np.testing.assert_array_equal([r[-1] for r in fast], inferred)

    def test_calculation_checks_only_consumed_inputs(self):
        from ko_variation.dataset import calculation_dataset
        with tempfile.TemporaryDirectory() as tmp:
            folder = example(Path(tmp))
            (folder/"loci.tsv.gz").unlink()
            (folder/"occurrences.bin").unlink()
            (folder/"similar_loci.npy").write_bytes(b"invalid")
            calculation_dataset(folder, False)
            with self.assertRaisesRegex(ValueError, "similar_loci"):
                calculation_dataset(folder, True)
            (folder/"placed_start.npy").write_bytes(b"invalid")
            with self.assertRaisesRegex(ValueError, "placed_start"):
                calculation_dataset(folder, False)

    def test_global_gate_preserves_bonferroni_family(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = example(root)
            out = root/"results"
            # Each margin would need at least 98 of 192 observations in both states.
            calculate.main(["--input",str(folder),"--tree",str(root/"tree"),"--out",str(out),
                            "--search","bounded","--min-cell-count","49"])
            stats = json.loads((out/"calculation_summary.json").read_text())
            self.assertEqual(stats["patterns"], 15)
            self.assertEqual(stats["bonferroni_tests"], 105)
            self.assertEqual(stats["search_counts"]["globally_ineligible"], 105)
            self.assertEqual(stats["search_counts"]["visited"], 105)
            self.assertEqual(stats["active_mask_summary"]["distinct_masks"], 0)
            self.assertIsNone(stats["hamming"]["mean_union"])
            self.assertIsNone(stats["effect_reuse"]["approximation_fraction"])
            self.assertEqual(stats["search_counts"]["eligible"], 0)
            self.assertEqual(read(out/"associations.tsv.gz"), [])
            self.assertFalse((out/"checkpoints/complete.fa").exists())

    def test_binary_patterns_keep_locus_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            X = synthetic()
            X[1] = X[0]
            X[1, -1] = -1
            with patch(__name__ + ".synthetic", return_value=X):
                folder = example(root)
            out = root/"binary"
            cmd = ["--tree", str(root/"tree"), "--input", str(folder), "--out", str(out),
                   "--mode", "production", "--distal-bp", "0"]
            calculate.main(cmd)
            work = out/"checkpoints"
            calls = np.load(work/"calls.npy")
            np.testing.assert_array_equal(calls, X == 1)
            patterns = np.load(work/"patterns.npy")
            self.assertEqual(patterns[0], patterns[1])
            stats = json.loads((out/"calculation_summary.json").read_text())
            self.assertEqual(stats["bonferroni_tests"], 91)
            self.assertEqual(stats["active_mask_summary"]["distinct_masks"], 1)
            self.assertEqual(stats["missing_calls"], 0)
            pairs = {int(r["predictor_locus"]): r for r in read(out/"associations.tsv.gz")}
            self.assertEqual(pairs[0]["missing_call_samples"], "0")
            self.assertEqual(pairs[1]["missing_call_samples"], "1")
            self.assertNotEqual(pairs[0]["min_gap_bp"], pairs[1]["min_gap_bp"])
            u, v = np.array([0, 1]), np.array([14, 14])
            args = (np.load(folder/"lengths.npy"), np.load(folder/"circles.npy"),
                    np.zeros(X.shape[1], dtype=bool))
            self.assertEqual(list(calculate.legacy_query(folder, work, calls, *args)(u, v)),
                             list(locus_index.indexed_gaps(folder, X.shape, *args)(u, v)))
            with self.assertRaisesRegex(ValueError, "Incompatible calculation"):
                calculate.main(cmd+["--resume", "--masked-calls"])
            calculate.main(cmd+["--resume"])
            self.assertEqual(json.loads((out/"calculation_summary.json").read_text())["new_fits"], 0)

    def test_screen_settings_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = example(root)
            out = root/"hierarchy"
            cmd = ["--input", str(folder), "--tree", str(root/"tree"), "--out", str(out),
                   "--search", "hierarchy"]
            calculate.main(cmd)
            identity = json.loads((out/"calculation_identity.json").read_text())
            for name in ("coarse_screen", "coarse_retain"):
                self.assertNotIn(name, identity["settings"])
            stats = json.loads((out/"calculation_summary.json").read_text())
            self.assertEqual(stats["coarse_screen"]["requested_pcs"], 40)
            self.assertEqual(stats["coarse_screen"]["retained_fraction"], .1)
            self.assertEqual(stats["bonferroni_tests"], 105)
            calculate.main(cmd+["--resume", "--coarse-screen", "pc", "--coarse-retain", ".10"])
            resumed = json.loads((out/"calculation_summary.json").read_text())
            self.assertTrue(resumed["reused_distances"])
            self.assertEqual(stats["coarse_screen"], resumed["coarse_screen"])
            for change in (["--coarse-screen", "none"], ["--coarse-retain", ".01"]):
                with self.assertRaisesRegex(ValueError, "Incompatible calculation"):
                    calculate.main(cmd+["--resume"]+change)

    def test_invalid_screen_settings(self):
        cmd = ["--input", "unused", "--tree", "unused", "--out", "unused"]
        for options in (["--search", "bounded", "--coarse-screen", "pc"],
                        ["--mode", "reference", "--coarse-retain", ".1"],
                        ["--search", "hierarchy", "--coarse-screen", "none", "--coarse-retain", "1"],
                        ["--search", "hierarchy", "--coarse-retain", "0"],
                        ["--search", "hierarchy", "--coarse-retain", "1.1"]):
            with self.subTest(options=options), patch("sys.stderr"), self.assertRaises(SystemExit) as error:
                calculate.main(cmd+options)
            self.assertEqual(error.exception.code, 2)

    def test_bounded_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = example(root)
            fast, ref = root/"fast", root/"ref"
            base = ["--tree", str(root/"tree"), "--input", str(folder), "--distal-bp","0",
                    "--min-cell-count","5","--masked-calls"]
            calculate.main(base+["--out",str(ref)])
            cmd = base+["--out",str(fast),"--search","bounded","--effect-backend","neighbour","--threads","2"]
            run_jobs = bounds.bounded_map

            def stop_after_one(*args, **kwargs):
                yield next(run_jobs(*args, **kwargs))
                raise RuntimeError("interrupted")

            with patch.object(bounds, "bounded_map", stop_after_one):
                with self.assertRaisesRegex(RuntimeError, "interrupted"):
                    calculate.main(cmd)
            calculate.main(cmd+["--resume"])
            def pairs(path):
                return {(r["predictor_locus"],r["response_locus"]):r for r in read(path/"associations.tsv.gz")}
            a, b = pairs(ref), pairs(fast)
            self.assertEqual(a.keys(), b.keys())
            self.assertEqual(len(a),14)
            for pair, row in b.items():
                self.assertEqual(row["beta_status"], "OK")
                self.assertAlmostEqual(float(row["beta"]), float(a[pair]["beta"]), delta=.10)
                self.assertEqual(row["measured"], a[pair]["measured"])
            stats = json.loads((fast/"calculation_summary.json").read_text())
            self.assertGreater(stats["cached_effect_methods"]["NEIGHBOUR"], 0)
            self.assertGreater(stats["audit"]["compared"], 0)
            self.assertGreater(stats["incomplete_eligible"], 0)
            self.assertEqual(stats["search_counts"]["visited"], 105)
            self.assertEqual(stats["active_mask_summary"]["distinct_masks"], 2)
            for target in (stats, json.loads((ref/"calculation_summary.json").read_text())):
                self.assertAlmostEqual(sum(target["wall_seconds"].values()), target["elapsed_seconds"])
                self.assertGreater(target["wall_seconds"]["gap_queries"], 0)
                self.assertTrue(all(t >= 0 for t in target["search_worker_seconds"].values()))
                self.assertGreater(target["search_worker_seconds"]["null"], 0)
            self.assertEqual(stats["effect_reuse"]["distinct_pairs"], len(b))
            self.assertEqual(stats["effect_reuse"]["approximated"], stats["cached_effect_methods"]["NEIGHBOUR"])
            c = stats["search_counts"]
            self.assertEqual(sum(c[k] for k in ("individual_pairs", "score_bound_pairs",
                                                "ineligible_pairs", "unscored_failures")), 105)
            with patch.object(calculate, "EXPORT_ROWS", 2), patch.object(distance_checkpoint, "PART_ROWS", 4):
                other = root/"other"
                calculate.main(base+["--out", str(other), "--mode", "production"])
                self.assertEqual(pairs(other), b)
            calculate.main(cmd+["--resume"])
            self.assertEqual(pairs(fast), b)
            resumed = json.loads((fast/"calculation_summary.json").read_text())
            self.assertEqual(resumed["new_fits"], 0)
            for key in ("search_worker_seconds", "hamming", "effect_reuse"):
                self.assertEqual(resumed[key], stats[key])
            for key in ("gap_queries", "index_build", "search", "effect_index", "effect_jobs"):
                self.assertEqual(resumed["wall_seconds"][key], 0)
            view = ["--input", str(folder), "--results", str(fast), "--bins", "5"]
            index = ["--index", str(root/"overview"/"tiles.sqlite")]
            visualise.main(view+index+["--out", str(root/"overview")])
            self.assertTrue((root/"overview"/"regions.tsv.gz").exists())
            zoom = ["--region","6:15,0:15"]
            visualise.main(view+zoom+["--out",str(root/"plain")])
            export = fast/"associations.tsv.gz"
            stamp = export.stat().st_mtime_ns+2_000_000_000
            os.utime(export, ns=(stamp,stamp))
            with patch("ko_variation.matrix_index.stream", side_effect=AssertionError("rescanned")):
                visualise.main(view+index+zoom+["--out",str(root/"indexed")])
            for file in ("bins.tsv.gz", "regions.tsv.gz"):
                plain, indexed = read(root/"plain"/file), read(root/"indexed"/file)
                if file == "bins.tsv.gz":
                    # Summation order can differ when tiles arrive in rank order.
                    for direct, tiled in zip(plain, indexed):
                        self.assertAlmostEqual(float(direct.pop("mean_beta")), float(tiled.pop("mean_beta")), places=12)
                self.assertEqual(plain, indexed)
            with patch.object(neighbour_effect, "frozen", side_effect=ArithmeticError):
                from ko_variation.locus_models import Models
                records = neighbour_effect.estimate(Models(fast/"checkpoints"), (14,list(range(10))))
                self.assertTrue(all(r[4] == "DENSE" for r in records))
