from __future__ import annotations

from pathlib import Path
import re
import os
import tempfile
from unittest.mock import patch
import unittest

from ko_variation import __version__
from ko_variation.dataset import compatible, dataset_key, LEGACY


class PackageMetadataTests(unittest.TestCase):
    def test_version(self) -> None:
        root = Path(__file__).resolve().parents[1]
        for package in (root, root / "kovar_research"):
            metadata = (package / "pyproject.toml").read_text(encoding="utf8")
            self.assertEqual(re.search(r'^version = "([^"]+)"', metadata, re.M)[1], __version__)

    def test_atomic_checkpoint_retry(self):
        from ko_variation.discovery_store import atomic_json
        busy = PermissionError("in use")
        busy.winerror = 32
        replace = os.replace
        with tempfile.TemporaryDirectory() as tmp, patch("ko_variation.discovery_store.time.sleep"):
            path = Path(tmp)/"progress.json"
            atomic_json(path, 1)
            with patch("ko_variation.discovery_store.os.replace", side_effect=busy) as attempt:
                with self.assertRaises(PermissionError):
                    atomic_json(path, 2)
                self.assertEqual(attempt.call_count, 4)
                self.assertEqual(path.read_text(), "1")

            def transient(src, dst):
                if retry.call_count == 1:
                    raise busy
                replace(src, dst)

            with patch("ko_variation.discovery_store.os.replace", side_effect=transient) as retry:
                atomic_json(path, 3)
                self.assertEqual(path.read_text(), "3")

    def test_discovery_store_resume(self):
        from ko_variation.dataset import fingerprints
        from ko_variation.null_identity import check_identity
        current = dict(code={"discovery_store.py": fingerprints("discovery_store")["discovery_store"],
                             "null_identity.py": "new"}, version="0.9.7", null_model_source_sha256="fit")
        source = Path(__file__).resolve().parents[1]/"ko_variation"/"discovery_store.py"
        previous = LEGACY["discovery_store"][int(b"\r\n" in source.read_bytes())]
        old = dict(current, code={"discovery_store.py": previous, "null_identity.py": "old"})
        self.assertTrue(check_identity(old, current))
        with self.assertRaises(ValueError):
            check_identity(dict(current, code={"discovery_store.py": "unknown"}), current)

    def test_resume_contract(self):
        current = dict(revision=1, dataset="calls", manifest="raw", tree="tree", settings={"alpha": .05},
                       numpy="2.3.4", code={"calculate": "new", "dataset": "new", "glmm": "same"})
        self.assertTrue(compatible(dict(current, code={"old": "hash"}, numpy="2.3.3"), current))
        for change in (dict(revision=2), dict(tree="other"), dict(settings={"alpha": .1}),
                       dict(dataset="other"), dict(numpy="2.4.0")):
            self.assertFalse(compatible(dict(current, **change), current))
        for ending in (0, 1):
            old = dict(current, dataset="raw", code={"glmm": "same", "calculate": LEGACY["calculate"][ending],
                                                    "dataset": LEGACY["dataset"][ending]})
            del old["revision"], old["manifest"]
            self.assertTrue(compatible(old, current))
            old["code"]["glmm"] = "unknown"
            self.assertFalse(compatible(old, current))

    def test_dataset_key_ignores_only_summary(self):
        manifest = dict(samples=["a", "b"], products={"presence.bin": "calls", "loci.tsv.gz": "map"})
        key = dataset_key(manifest)
        manifest["products"]["reconstruction_summary.json"] = "timing"
        self.assertEqual(key, dataset_key(manifest))
        self.assertNotEqual(key, dataset_key(dict(manifest, samples=["b", "a"])))
        manifest["products"]["loci.tsv.gz"] = "changed"
        self.assertNotEqual(key, dataset_key(manifest))


if __name__ == "__main__":
    unittest.main()
