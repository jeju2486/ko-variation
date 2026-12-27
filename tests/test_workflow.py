"""Synthetic contigs, Panaroo tables, community-wide locus calls and separate consumers."""
import csv
import gzip
import json
from importlib.util import find_spec
from pathlib import Path
import tempfile
import unittest

import numpy as np

from ko_variation import reconstruct, neighbourhood as nh, locus_calls as lc
from ko_variation.dataset import OCCURRENCE


def read(path):
    with gzip.open(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def example(root, layouts, catalog="X", complete=True):
    """One letter is a sequence. Bars delimit independently assembled contigs."""
    rng = np.random.default_rng(713)
    seq = {k: "".join(rng.choice(list("ACGT"), 19)) for k in "ABCDEFGHXYUVZ"}
    genes = "ABCDEFGHY"
    pan = root / "pan"
    assemblies = root / "assemblies"
    pan.mkdir(exist_ok=True)
    assemblies.mkdir(exist_ok=True)
    ids = list(layouts)
    with (pan/"gene_presence_absence.csv").open("w", newline="") as table, \
         (pan/"gene_data.csv").open("w", newline="") as annotations:
        writer, data = csv.writer(table), csv.writer(annotations)
        writer.writerow(["Gene", "Non-unique Gene name", "Annotation", *ids])
        data.writerow(["gff_file", "scaffold_name", "clustering_id", "annotation_id", "dna_sequence"])
        for family in genes:
            writer.writerow([family, "", "", *(family if family in layouts[s] else "" for s in ids)])
            for s in ids:
                if family in layouts[s]:
                    data.writerow([s, "ctg", "id_"+family, family, seq[family]])
    manifest = ["sample\tassembly\tcomplete\n"]
    calls = []
    for s, layout in layouts.items():
        chunks = []
        for j, contig in enumerate(layout.strip("-").split("|")):
            dna = "".join(seq[k] for k in contig)
            chunks.append(f">ctg{j}\n"+(lc.reverse_complement(dna) if layout.startswith("-") else dna)+"\n")
        (assemblies/f"{s}.fa").write_text("".join(chunks))
        manifest.append(f"{s}\tassemblies/{s}.fa\t{int(complete)}\n")
        calls.append(f">{s}\n"+"".join("C" if k in layout else "A" for k in catalog)+"\n")
    (root/"input.fa").write_text("".join(calls))
    (root/"assembly.tsv").write_text("".join(manifest))
    (root/"unitigs").write_text("".join(f"{j} {seq[k]}\n" for j,k in enumerate(catalog)))
    return ["--panaroo", str(pan), "--unitigs", str(root/"unitigs"), "--fasta", str(root/"input.fa"),
            "--assemblies", str(root/"assembly.tsv"), "--threads", "2"]


@unittest.skipUnless(find_spec("ahocorasick"), "Install .[loci]")
class Reconstruction(unittest.TestCase):
    def test_calculate_reclassify_and_render(self):
        from ko_variation import calculate
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            layouts = {}
            for i in range(96):
                x = i < 48
                y = i < 40 or 48 <= i < 56
                layouts[f"s{i}"] = ("AB"+("X" if x else "")+("C" if i else "")+
                                    ("U" if y else "")+"DE"+("V" if x else "")+"FG")
            args = example(root, layouts, "XUV")
            data, results = root/"input", root/"results"
            reconstruct.main(args+["--out", str(data)])
            tree = root/"root.nwk"
            tree.write_text("("+",".join(f"{s}:1" for s in layouts)+");")
            run = ["--input", str(data), "--tree", str(tree), "--out", str(results),
                   "--min-cell-count", "4", "--distal-bp"]
            calculate.main(run+["38"])
            summary = results/"calculation_summary.json"
            self.assertEqual(json.loads(summary.read_text())["distance_counts"], {"LOCAL": 2})
            self.assertFalse((results/"matrix.html").exists())
            calculate.main(run+["37", "--resume"])
            stats = json.loads(summary.read_text())
            self.assertTrue(stats["reused_distances"])
            self.assertEqual(stats["new_fits"], 1)
            self.assertEqual(stats["distance_counts"], {"LOCAL": 1, "DISTAL": 1})
            rows = read(results/"associations.tsv.gz")
            self.assertEqual({r["min_gap_bp"] for r in rows}, {"0","38"})
            self.assertGreater(float(next(r["beta"] for r in rows if r["distance_status"]=="DISTAL")), 0)
            calculate.main(run+["37", "--resume"])
            self.assertEqual(json.loads(summary.read_text())["new_fits"], 0)
            with self.assertRaisesRegex(ValueError, "Incompatible"):
                calculate.main(run+["37", "--resume", "--alpha", "0.1"])
            from ko_variation import visualise
            plot = root/"plot"
            visualise.main(["--input", str(data), "--results", str(results), "--out", str(plot)])
            bins = read(plot/"bins.tsv.gz")
            self.assertEqual(len(bins), 2)
            self.assertEqual({r["min_gap_bp"] for r in bins}, {"38"})
            self.assertEqual(json.loads((plot/"visualisation.json").read_text())["fits"], 1)
            page = (plot/"matrix.html").read_text(encoding="utf8")
            self.assertNotIn("/*TILES*/", page)
            self.assertIn("Mean signed", page)
            cell = bins[0]
            i, j = int(cell["row"]), int(cell["column"])
            visualise.main(["--input", str(data), "--results", str(results), "--out", str(root/"zoom"),
                            "--region", f"{i}:{i+1},{j}:{j+1}"])
            self.assertEqual(len(read(root/"zoom/bins.tsv.gz")), 1)
            with (results/"associations.tsv.gz").open("ab") as handle:
                handle.write(b"changed")
            with self.assertRaisesRegex(ValueError, "changed"):
                visualise.main(["--input", str(data), "--results", str(results), "--out", str(plot)])

    def test_subset_manifest_and_panaroo_identifier(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = example(root, dict(a="ABXCD", b="ABCD"))
            manifest = root/"assembly.tsv"
            manifest.write_text("sample\tassembly\tcomplete\tcircular\n"
                                "a\tassemblies/a.fa\t\t\nb\tassemblies/b.fa\tyes\t ctg0 \n"
                                "extra\tunused.fna\t0\t\n")
            data = root/"pan"/"gene_data.csv"
            with data.open() as f:
                rows = list(csv.reader(f))
            with data.open("w", newline="") as f:
                csv.writer(f).writerows([r[:2]+r[3:] for r in rows])
            with gzip.open(root/"units.gz", "wb") as f:
                f.write((root/"unitigs").read_bytes())
            args[3] = str(root/"units.gz")
            out = root/"out"
            out.mkdir()
            (out/"run.log").write_text("running")
            (out/"notes.md").write_text("keep")
            reconstruct.main(args+["--out", str(out)])
            self.assertNotIn("run.log", json.loads((out/"manifest.json").read_text())["products"])
            self.assertNotIn("notes.md", json.loads((out/"manifest.json").read_text())["products"])
            self.assertEqual(reconstruct.main(["--out", str(out), "--resume"]), 0)
            self.assertEqual((out/"notes.md").read_text(), "keep")
            self.assertEqual([r["complete"] for r in read(out/"samples.tsv.gz")], ["0","1"])
            self.assertTrue(any(r["circular"]=="1" for r in read(out/"contigs.tsv.gz")))
            with manifest.open("a") as f:
                f.write("a\tsecond.fa\t0\t\n")
            with self.assertRaisesRegex(ValueError, "duplicate"):
                reconstruct.sources(manifest, ["a","b"])

    def test_population_not_max_copy_number(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            layouts = dict(a="ABXCD", b="ABXYCD", c="-EFXGH", d="ABX|GH", e="X|ABCD", f="ABCD")
            args = example(root, layouts)
            out = root/"dataset"
            cmd = args + ["--out", str(out)]
            self.assertEqual(reconstruct.main(cmd), 0)
            calls = read(out/"presence_absence.tsv.gz")
            self.assertEqual(len(calls), 2)
            self.assertEqual([calls[0][s] for s in layouts], ["1","1","0","1","NA","0"])
            self.assertEqual([calls[1][s] for s in layouts], ["0","0","1","0","NA","0"])
            self.assertEqual(reconstruct.main(cmd+["--resume"]), 0)
            occ = np.fromfile(out/"occurrences.bin", dtype=OCCURRENCE)
            self.assertTrue(occ["reverse"][2])
            self.assertEqual(occ["locus"][-1], -1)
            self.assertEqual(occ["evidence"][3], 2)
            self.assertEqual(occ["evidence"][4], 0)
            summary = json.loads((out/"reconstruction_summary.json").read_text())
            self.assertEqual(summary["original_unfiltered"]["variable_patterns"], 1)
            self.assertEqual(summary["reconstructed_unfiltered"]["incomplete_patterns"], 2)
            self.assertEqual(summary["reconstructed_unfiltered"]["pairs_with_missing_calls"], 1)
            args = example(root, dict(reversed(list(layouts.items()))))
            second = root/"second"
            reconstruct.main(args+["--out",str(second)])
            self.assertEqual(calls, read(second/"presence_absence.tsv.gz"))
            with self.assertRaisesRegex(ValueError, "Incompatible"):
                reconstruct.main(cmd+["--resume"])

    def test_only_consensus_and_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = example(root, dict(a="ABXCD", b="X|ABCD", c="ABCD", d="ABXCD"))
            args[7] = str(root/"assemblies")
            reconstruct.main(args+["--out", str(root/"output")])
            occ = np.fromfile(root/"output/occurrences.bin", dtype=OCCURRENCE)
            self.assertEqual(occ["evidence"].tolist(), [1,3,1])
            self.assertEqual(occ["locus"].tolist(), [0,0,0])

    def test_duplicate_and_draft_absence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = example(root, dict(a="ABXCDEFXGH", b="ABXCD", c="EFXGH", d="ABCD"), complete=False)
            reconstruct.main(args+["--out", str(root/"out")])
            calls = read(root/"out/presence_absence.tsv.gz")
            self.assertEqual([(r["a"], r["b"], r["c"], r["d"]) for r in calls],
                             [("1","1","NA","0"), ("1","NA","1","0")])

    def test_draft_local_absence_requires_intact_flanks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = example(root, dict(a="ABXCDEFXGH", b="ABXCDEFGH", c="ABXCDEF|GH",
                                      d="ABCDEFGH"), complete=False)
            reconstruct.main(args+["--out", str(root/"out"), "--local-absence"])
            calls = read(root/"out"/"presence_absence.tsv.gz")
            self.assertEqual([(r["b"],r["c"]) for r in calls], [("1","1"), ("0","NA")])

    def test_ambiguous_partial_context(self):
        a, b, c = ("", ("B","A"), ("C",)), ("", ("B","A"), ("G",)), ("", ("B",), ())
        prototypes, labels = nh.classify({a: 8, b: 1, c: 1, nh.EMPTY: 1})
        self.assertEqual(len(prototypes), 2)
        self.assertNotIn(c, labels)
        self.assertNotIn(nh.EMPTY, labels)

    def test_context_extension_and_opposite_fragments(self):
        a = ("", ("B","A"), ("C","D"))
        b = ("", ("B","F"), ("C","H"))
        partial = ("", ("B","F"), ())
        short = ("", ("B",), ())
        prototypes, labels = nh.classify({a: 50, b: 1, partial: 2, short: 1})
        self.assertEqual(len(prototypes), 2)
        self.assertEqual(labels[partial][0], labels[b][0])
        self.assertNotIn(short, labels)
        self.assertFalse(nh.classify({short: 2, ("", (), ("A",)): 5})[1])

    def test_consensus_is_not_a_measured_gap(self):
        from ko_variation import calculate
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = example(root, dict(a="ABXCDUEF", b="X|ABCDUEF", c="ABCD", d="ABXCDUEF"), "XU")
            # d has an explicit positive call but no checked assembly.
            table = root/"assembly.tsv"
            table.write_text(table.read_text().replace("assemblies/d.fa\t1", "-\t0"))
            data, work = root/"data", root/"work"
            reconstruct.main(args+["--out",str(data)])
            work.mkdir()
            np.save(work/"calls.npy", np.array([[1,1,0,1],[1,1,0,1]], dtype="i1"))
            np.save(work/"patterns.npy", np.arange(2))
            with patch("ko_variation.calculate.expanded", new=lambda *_: [(0,1,0,1,0,0,0)]):
                row, = calculate.measure(data, work, None)
            self.assertEqual(row[7:], (38,3,1,1,1,0,2))

    def test_reviewed_conflicts_resume_from_096_without_search(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root/"out"
            cmd = example(root, dict(a="ABXCDEFXGH", b="ABXCD", c="EFXGH", d="ABCD"),
                          complete=False) + ["--out", str(out), "--local-absence"]
            (root/"input.fa").write_text(">a\nA\n>b\nC\n>c\nC\n>d\nA\n")
            with self.assertRaisesRegex(ValueError, "contradicts"):
                reconstruct.main(cmd)
            original = (out/"original.npy").read_bytes()
            identity = out/"reconstruction_identity.json"
            previous = json.loads(identity.read_text())
            previous["code"]["reconstruct"] = reconstruct.PREVIOUS_RECONSTRUCT[0]
            identity.write_text(json.dumps(previous))
            audit = root/"check.tsv"
            header = "sample\thit_but_A\texample_unitig_ids_0based\n"
            tail = "b\t0\t-\nc\t0\t-\nd\t0\t-\n# summary\n"
            resume = cmd + ["--resume", "--reviewed-conflicts", str(audit)]
            with patch.object(reconstruct, "locate", side_effect=AssertionError("remapped")):
                audit.write_text(header+"a\t2\t0\n"+tail)
                with self.assertRaisesRegex(ValueError, "incomplete conflict"):
                    reconstruct.main(resume)
                audit.write_text(header+"a\t1\t1\n"+tail)
                with self.assertRaisesRegex(ValueError, "differ from the reviewed"):
                    reconstruct.main(resume)
                self.assertEqual(json.loads(identity.read_text()), previous)
                audit.write_text(header+"a\t1\t0\n"+tail)
                with self.assertRaisesRegex(ValueError, "Incompatible"):
                    reconstruct.main([v for v in resume if v != "--local-absence"])
                path = out/".placements"/"0.npy"
                checkpoint = path.read_bytes()
                path.unlink()
                with self.assertRaisesRegex(ValueError, "Missing placement"):
                    reconstruct.main(resume)
                path.write_bytes(b"corrupt")
                with self.assertRaisesRegex(ValueError, "Corrupt placement"):
                    reconstruct.main(resume)
                path.write_bytes(checkpoint)
                reconstruct.main(resume)
                reconstruct.main(cmd+["--resume"])
            self.assertEqual((out/"original.npy").read_bytes(), original)
            self.assertEqual(read(out/"placement_conflicts.tsv.gz"), [{"sample":"a", "unitig":"0"}])
            calls = read(out/"presence_absence.tsv.gz")
            self.assertEqual([(r["a"],r["b"],r["c"],r["d"]) for r in calls],
                             [("NA","1","NA","0"), ("NA","NA","1","0")])
            occ = np.fromfile(out/"occurrences.bin", dtype=OCCURRENCE)
            self.assertEqual(occ["locus"][occ["sample"] == 0].tolist(), [-1,-1])
            self.assertFalse(np.load(out/"placed_contig.npy")[:, 0].any())
            self.assertTrue(np.load(out/"placed_contig.npy")[:, 1:].any())
            summary = json.loads((out/"reconstruction_summary.json").read_text())
            self.assertEqual(summary["placement_conflicts"], 1)

    def test_contradiction_and_restart_from_placements(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = example(root, dict(a="ABXCD", b="ABCD", c="ABCD", d="ABXCD"))
            cmd = args+["--out",str(root/"out")]
            def interrupt(*_):
                raise RuntimeError("interrupted")
            with patch("ko_variation.reconstruct.emit", new=interrupt):
                with self.assertRaisesRegex(RuntimeError, "interrupted"):
                    reconstruct.main(cmd)
            with patch("ko_variation.neighbourhood.anchor_positions", side_effect=AssertionError("remapped")):
                reconstruct.main(cmd+["--resume"])
            (root/"input.fa").write_text(">a\nA\n>b\nA\n>c\nA\n>d\nC\n")
            with self.assertRaisesRegex(ValueError, "contradicts"):
                reconstruct.main(args+["--out",str(root/"invalid")])
