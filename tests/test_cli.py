"""Contracts for the direct-discovery public entry point."""
import contextlib
import io
import unittest
from unittest.mock import patch
from ko_variation import __version__
from ko_variation.cli import main

class CommandLineContractTests(unittest.TestCase):
    def test_version(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            self.assertEqual(main(["--version"]), 0)
        self.assertEqual(output.getvalue().strip(), f"KO-Variation {__version__}")

    def test_discover_alias_forwards_arguments(self):
        with patch("ko_variation.discovery.main", return_value=0) as discover:
            self.assertEqual(main(["discover", "--help"]), 0)
            discover.assert_called_once_with(["--help"])

    def test_default_invokes_discovery(self):
        with patch("ko_variation.discovery.main", return_value=0) as discover:
            main(["--help"])
            discover.assert_called_once_with(["--help"])

    def test_retired_loci_points_to_three_tools(self):
        with self.assertRaisesRegex(SystemExit, "kovar-reconstruct.*kovar-calculate.*kovar-visualise"):
            main(["loci", "--help"])

    def test_three_tool_versions(self):
        from ko_variation import reconstruct, calculate, visualise
        for module in (reconstruct, calculate, visualise):
            output = io.StringIO()
            with contextlib.redirect_stdout(output), self.assertRaises(SystemExit) as stop:
                module.main(["--version"])
            self.assertEqual(stop.exception.code, 0)
            self.assertEqual(output.getvalue().strip(), __version__)

    def test_retired_pair_scanner_is_explicit(self):
        with self.assertRaisesRegex(SystemExit, "v0.8.3"):
            main(["--pairs", "old.tsv"])
