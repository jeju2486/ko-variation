"""Conditional product validation, ground truth and interrupted restart."""
from collections import Counter
from itertools import combinations
import gzip
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.conditional import panel, results, compare
from ko_variation import cleaner, conditional, visualise
from ko_variation.calculate import main


class ConditionalTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.tree = panel(self.root)

    def calculate(self, name, mode="production", *options):
        out = self.root/name
        main(["--input", str(self.root), "--tree", str(self.tree), "--out", str(out),
              "--mode", mode, *options])
        return json.loads((out/"conditional_summary.json").read_text())

    def test_truth_and_resume(self):
        reference = self.calculate("fresh", "reference")
        original = conditional.bounded_map

        def interrupt(*args, **kwargs):
            for i, result in enumerate(original(*args, **kwargs)):
                yield result
                if i == 6:
                    raise InterruptedError

        with patch.object(conditional, "bounded_map", interrupt), self.assertRaises(InterruptedError):
            self.calculate("continued")
        db = sqlite3.connect(self.root/"continued"/"conditional.sqlite")
        try:
            self.assertEqual(db.execute("SELECT count(*) FROM done").fetchone()[0], 7)
        finally:
            db.close()
        fast = self.calculate("continued", "production", "--resume", "--threads", "2")
        fresh = self.calculate("bounded")
        # Gzip headers record the time of export. Compare decoded records below.
        volatile = {"elapsed_seconds", "features_digest", "associations_digest"}
        self.assertEqual({k: v for k, v in fast.items() if k not in volatile},
                         {k: v for k, v in fresh.items() if k not in volatile})
        hits = results(self.root/"continued")
        compare(results(self.root/"fresh"), hits)
        compare(results(self.root/"bounded"), hits)
        self.assertEqual(fast["eligible_labels"], reference["exact_scores"])
        self.assertLess(fast["exact_scores"], reference["exact_scores"])
        self.assertEqual(fast["bonferroni_tests"], 172)
        self.assertEqual(fast["significant_tests"], 11)
        self.assertEqual(Counter(r["component"] for r in hits),
                         {"CC": 1, "CV": 3, "VC": 3, "VV": 9})
        self.assertEqual({"".join(sorted((r["response_locus"], r["predictor_locus"])))
                          for r in hits}, {"AB", "CD", "EF", "GH"})
        for r in hits:
            self.assertEqual(r["effect_status"], "OK")
            self.assertEqual(r["minimum_gap_bp"], "19900")
            negative = sum(r[k].endswith("0") for k in ("response", "predictor")) == 1
            self.assertEqual(float(r["beta"]) < 0, negative)
            if r["response"] == "mD" and r["predictor"] == "mC":
                self.assertEqual(int(r["n"]), sum(i % 23 != 0 and i % 19 != 0 for i in range(320)))
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            self.calculate("continued", "production", "--resume", "--alpha", ".01")
        (self.root/"intervals.tsv").write_text("changed")
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            self.calculate("continued", "production", "--resume")

    def test_eligibility_against_explicit_rows(self):
        samples, groups, _ = cleaner.load(self.root, .05)
        def unpack(bits):
            return np.array([bool(bits & (1 << i)) for i in range(len(samples))])
        for minimum in (20, 42, 75):
            expected = {}
            for j, i in combinations(range(len(groups)), 2):
                x, xs = groups[j]
                y, ys = groups[i]
                if all(a.locus == b.locus for a in xs for b in ys):
                    continue
                keep = unpack(x.mask) & unpack(y.mask)
                cells = np.bincount((unpack(x.bits) + 2*unpack(y.bits))[keep], minlength=4)
                if min(cells) >= minimum:
                    expected[i, j] = tuple(cells)
            actual = {}
            for i in range(len(groups)):
                jobs = conditional.candidates(groups, i, minimum, True, Counter())
                for predictors in jobs.values():
                    for pairs in predictors.values():
                        for j, cells in pairs:
                            actual[i, j] = cells
            self.assertEqual(actual, expected)

    def test_contract(self):
        path = self.root/"marker_callable.tsv"
        data = path.read_text()
        path.write_text(data.replace("s0\ts1", "s1\ts0", 1))
        with self.assertRaisesRegex(ValueError, "sample order"):
            cleaner.load(self.root, .05)
        path.write_text(data.replace("mD", "unknown"))
        with self.assertRaisesRegex(ValueError, "IDs"):
            cleaner.load(self.root, .05)
        path.unlink()
        with self.assertRaises(FileNotFoundError):
            self.calculate("missing")

    def test_runner_without_unitigs(self):
        run = self.root/"run"
        graph = run/"graph"
        graph.mkdir(parents=True)
        tree = panel(graph, markers=False)
        out = self.root/"calculation"
        args = ["--tree", str(tree), "--mode", "production", "--out", str(out)]
        main(args+["--input", str(run)])
        main(args+["--input", str(graph), "--resume"])
        summary = json.loads((out/"conditional_summary.json").read_text())
        self.assertEqual(summary["marker_catalogue_size"], 0)
        self.assertEqual(summary["retained_by_kind"], {"carriage": 5, "allele": 10})
        self.assertEqual(summary["bonferroni_tests"], 98)
        hits = results(out)
        self.assertEqual(Counter(r["component"] for r in hits),
                         {"CC": 1, "CV": 2, "VC": 2, "VV": 4})
        view = self.root/"view"
        command = ["--input", str(run), "--results", str(out), "--out", str(view)]
        visualise.main(command)
        html = (view/"matrix.html").read_text(encoding="utf8")
        data, _ = json.JSONDecoder().raw_decode(html.split("const data=", 1)[1])
        self.assertEqual({p[6] for p in data["pairs"]}, {r["test_id"] for r in hits})
        self.assertEqual({f["kind"] for f in data["loci"].values()}, {"carriage", "allele"})
        with gzip.open(out/"conditional_features.tsv.gz", "rt") as stream:
            self.assertEqual(len(stream.readlines()), 16)
        calls = graph/"carriage.tsv"
        original = calls.read_bytes()
        calls.write_bytes(original+b"\n")
        with self.assertRaisesRegex(ValueError, "do not match"):
            visualise.main(command)
        calls.write_bytes(original)
        for name in cleaner.MARKER_FILES:
            (graph/name).unlink()
        self.assertEqual(len(cleaner.load(graph, .05)[1]), summary["retained_patterns"])
        with self.assertRaisesRegex(ValueError, "Incompatible"):
            main(args+["--input", str(run), "--resume"])
        (graph/"graph.json").write_text("{}")
        with self.assertRaisesRegex(ValueError, "do not match"):
            visualise.main(command)

    def test_gap(self):
        spans = {("a", 0): [("c", 2, 10, 100)], ("b", 0): [("c", 80, 98, 100)]}
        self.assertEqual(cleaner.distance(spans, "a", "b", 1, 3), (3, 1, 1, "proximal"))
        self.assertEqual(cleaner.distance(spans, "a", "b", 3, 2), (3, 1, 2, "unresolved"))
