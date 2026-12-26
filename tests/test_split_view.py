"""Split effect peaks and offline locus details."""
import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from ko_variation import visualise
from ko_variation.dataset import SCHEMA
from ko_variation.discovery_store import atomic_json, digest, write_gzip


def example(root):
    folder = root/"input"
    folder.mkdir()
    write_gzip(folder/"genomic_order.tsv.gz", ["rank", "locus"], enumerate(range(4)))
    write_gzip(folder/"loci.tsv.gz", ["locus", "family", "unitig", "copy"],
               [(i, "A" if i < 3 else "B", i, 1) for i in range(4)])
    write_gzip(folder/"unitigs.tsv.gz", ["unitig", "sequence"], enumerate(["AC", "GT", "AG", "TT"]))
    (folder/"presence.bin").write_bytes(bytes([128, 64, 128, 48]))
    (folder/"missing.bin").write_bytes(bytes([48, 48, 48, 0]))
    atomic_json(folder/"manifest.json", dict(schema=SCHEMA, samples=list("abcd"), loci=4,
                                            products={p.name: digest(p) for p in folder.iterdir()}))
    write_gzip(root/"patterns.tsv.gz", ["locus", "pattern"], enumerate([0, 1, 0, 2]))
    path = root/"associations.tsv.gz"
    write_gzip(path, ["predictor_locus", "response_locus", "beta", "beta_status", "beta_method",
                      "min_gap_bp", "measured", "unknown", "unchecked", "distance_status"],
               [(i, 3, beta, "OK", "DENSE", 200, 1, 0, 0, "DISTAL")
                for i, beta in [(2, 2.4), (1, -2.3), (0, 2.4)]])
    atomic_json(root/"calculation_summary.json", dict(dataset=digest(folder/"manifest.json"),
                                                     distal_bp=100, associations_digest=digest(path)))
    return ["--input", str(folder), "--results", str(root)]


class SplitView(unittest.TestCase):
    def test_opposite_peaks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = example(root)+["--bins", "1"]
            visualise.main(args+["--out", str(root/"view")])
            with gzip.open(root/"view/bins.tsv.gz", "rt") as f:
                row, = csv.DictReader(f, delimiter="\t")
            self.assertEqual((row["count"], row["positive"], row["negative"]), ("3", "2", "1"))
            self.assertEqual((row["positive_peak_beta"], row["negative_peak_beta"]), ("2.4", "-2.3"))
            self.assertEqual((row["positive_predictor"], row["negative_predictor"]), ("0", "1"))
            page = (root/"view/matrix.html").read_text(encoding="utf8")
            data, _ = json.JSONDecoder().raw_decode(page.split("const data=", 1)[1])
            self.assertEqual(len(data["pairs"]), 3)
            self.assertEqual(data["loci"]["2"]["complement"], 1)
            self.assertEqual(data["loci"]["1"]["complement"], 0)
            self.assertEqual(data["sequences"]["2"], "AG")
            visualise.main(args+["--out", str(root/"small"), "--detail-limit", "2"])
            self.assertIn("const data=null", (root/"small/matrix.html").read_text(encoding="utf8"))
