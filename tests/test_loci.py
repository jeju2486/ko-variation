"""Synthetic ground truth for coordinate-aware KOVAR discovery."""
from importlib.util import find_spec
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from ko_variation import glmm, kinship, locus_calls as lc
from ko_variation.locus_models import Models
from ko_variation.locus_results import evidence


class LocusTests(unittest.TestCase):
    def test_interval_gaps_match_explicit_base_sets(self):
        rng = np.random.default_rng(490)
        starts = rng.integers(0, 50, size=(160, 1))
        sizes = rng.integers(1, 50, size=160)
        a = np.arange(0, 160, 2)
        b = a+1
        ones = np.ones_like(starts)
        observed = evidence(ones, ones, starts, sizes, np.array([0,50]), a, b, 2)
        for u, v, row in zip(a,b,observed):
            x = starts[u,0] + np.arange(sizes[u])
            y = starts[v,0] + np.arange(sizes[v])
            delta = np.abs(x[:,None]-y) % 50
            self.assertEqual(row[1], max(0, np.minimum(delta,50-delta).min()-1))

    def test_two_column_tree_fit_and_dense_fallback(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            tree = root/"tree"
            names = [f"s{i}" for i in range(96)]
            tree.write_text("("+",".join("("+",".join(f"s{i}:.3" for i in range(j,j+12))+"):1.5"
                                         for j in range(0,96,12))+");")
            rng = np.random.default_rng(4)
            x = rng.integers(0, 2, 96)
            y = rng.binomial(1, np.repeat([.15,.2,.25,.3,.55,.6,.65,.7],12)+.2*x)
            calls = np.array([x,y], dtype=np.int8)
            calls[0, 2:6] = -1
            for name, data in dict(calls=calls, representatives=np.arange(2),
                                   complete=[False,True], covariance=kinship.build_tree_covariance(tree,names).K).items():
                np.save(root / name, data)
            models = Models(root, tree, names, engine="python", tree_nulls=True, tree_effects=True)
            dense = Models(root)
            job = (1, 0, 1, 1, 1.)
            self.assertAlmostEqual(models.score(job)[4][0][2], dense.score(job)[4][0][2], places=6)
            del dense
            accelerated = models.effect((0,1))
            with patch("ko_variation.locus_tree.fit", return_value=None):
                direct = models.effect((0,1))
            self.assertEqual(accelerated[3:], ("OK","TREE"))
            self.assertEqual(direct[3:], ("OK","DENSE_FALLBACK"))
            self.assertAlmostEqual(accelerated[2], direct[2], places=5)
            del models

    def test_zero_depth_subset_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            calls = np.array([[0, 0, 1, 1, -1], [0, 1, 0, 1, 1]], dtype=np.int8)
            for name, data in dict(calls=calls, representatives=np.arange(2),
                                   complete=[False, True], covariance=np.diag([0., 0., 0., 0., 1.])).items():
                np.save(root / name, data)
            models = Models(root)
            self.assertEqual(models.score((1, 0, 1, 1, 1.))[5], [(0, 1, "ZERO_TREE_DEPTH")])
            self.assertEqual(models.effect((0, 1))[3], "ZERO_TREE_DEPTH")
            del models

    def test_geometry(self):
        a = np.array([[1]*6, [1]*6, [1]*6, [1]*6, [1]*6, [1]*6, [-1]*6])
        c = np.array([[1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6],
                      [1, 2, 3, 4, 7, -2], [7]*6, [1, 2, 3, 4, 5, 6], [-1]*6])
        s = np.array([[0]*6, [95, 50, 50, 50, 50, 50], [50]*6,
                      [50]*6, [50]*6, [50, 50, 50, 50, 50, 15], [0]*6])
        rings = np.array([0, 100, 0, 0, 0, 0, 0, 0])
        def measure():
            return list(evidence(a, c, s, np.full(7, 10), rings, np.zeros(6, int), np.arange(1,7), 5))
        rows = measure()
        self.assertEqual(rows[0][:2], ("LOCAL", 0))  # wraps through origin
        self.assertEqual(rows[1][:2], ("DISTAL", 40))
        self.assertEqual(rows[2], ("DISTAL", 40, 6, 4, 1, 1, 0))
        self.assertEqual(rows[3][:2], ("UNRESOLVED", None))
        self.assertEqual(rows[4][:2], ("LOCAL", 5))  # one isolate at cutoff
        self.assertEqual(rows[5][:2], ("UNRESOLVED", None))
        s[3, 0] = 6
        self.assertEqual(measure()[2][:2], ("LOCAL", 0))  # overrides unknown and unchecked
        a[2, 1] = -1
        self.assertEqual(measure()[1], ("DISTAL", 40, 5, 5, 1, 0, 1))

    def test_masked_model_matches_explicit_subset(self):
        rng = np.random.default_rng(712)
        calls = rng.integers(0, 2, (4, 100), dtype=np.int8)
        calls[0, :7] = -1
        calls[1, 34:38] = -1
        calls[3, 17:28] = -1
        K = np.power(.68, np.abs(np.subtract.outer(np.arange(100), np.arange(100))))
        with tempfile.TemporaryDirectory() as root:
            folder = Path(root)
            for name, data in dict(calls=calls, representatives=np.arange(4),
                                   complete=(calls >= 0).all(axis=1), covariance=K).items():
                np.save(folder / name, data)
            models = Models(folder)
            for v, count in [(1, 1), (2, 2), (3, 3)]:
                _, _, _, eligible, hits, failed = models.score((v, 0, count, 1, 1.))
                self.assertFalse(failed)
                self.assertEqual(eligible, count)
                self.assertEqual(len(hits), count)
                for u, _, p in hits:
                    mask = (calls[u] >= 0) & (calls[v] >= 0)
                    x, y = calls[[u, v]][:, mask]
                    sub = K[np.ix_(mask, mask)]
                    fit, cache = glmm.fit_null_glmm(v, y, sub)
                    expected, = glmm.score_predictor_block(x, cache, compute_spa_adjustment=False)
                    self.assertAlmostEqual(expected.p_score, p, places=6)
            direct, _ = glmm.fit_logistic_mixed(y, sub, covariates=x[:, None])
            self.assertAlmostEqual(models.effect((u,v))[2], direct.beta[1], places=6)
            del models

    @unittest.skipUnless(find_spec("ahocorasick"), "Install .[loci]")
    def test_origin_crossing_palindrome_and_overlap(self):
        with tempfile.TemporaryDirectory() as folder:
            src = Path(folder)/"u"
            src.write_text("0 ATAT\n1 AAAAA\n")
            seq, machine = lc.matcher(src)
            hits = list(lc.occurrences(machine, {"a":"ATCCAT","b":"AAAAAA"}, {"a"}, 5))
            self.assertEqual(hits, [(0,0,4,False),(1,1,0,False),(1,1,1,False)])
