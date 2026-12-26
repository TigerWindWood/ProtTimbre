"""Probe a real CPU installation and guard against mixed output directories."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import test_suite
from test_structure import fixture
from test_suite import EX

from prottimbre.cli import main
from prottimbre.verify import check_results


class EndToEnd(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.out = self.root / "assessment"

    def run_cli(self, *args, status=0):
        output = io.StringIO()
        with redirect_stdout(output), redirect_stderr(output):
            result = main(list(map(str, args)))
        self.assertEqual(result, status, output.getvalue())
        return output.getvalue()

    def test_smoke_test_is_opt_in_and_rejects_cached_outputs(self):
        with patch("prottimbre.engine.invoke", side_effect=AssertionError):
            self.run_cli("doctor")
            self.run_cli("doctor", "--require-all", "--smoke-test", self.out, status=3)
        self.assertFalse(self.out.exists())
        output = self.run_cli("doctor", "--smoke-test", self.out)
        self.assertIn("Smoke test passed", output)
        self.assertEqual(check_results(self.out)["coverage"]["predicted"], 2)
        snapshot = {p: p.read_bytes() for p in self.out.iterdir()}
        self.run_cli("doctor", "--smoke-test", self.out, status=1)
        self.assertEqual(snapshot, {p: p.read_bytes() for p in self.out.iterdir()})

    def test_live_check_handles_good_and_failed_external_interfaces(self):
        args = ("doctor", "--smoke-test", self.out, "--require-all", "--config", EX / "models.json")
        with (
            patch("prottimbre.doctor.check", return_value=[]),
            patch(
                "prottimbre.adapters.external", side_effect=test_suite.Pipeline.synthetic_external
            ) as invoke,
        ):
            self.run_cli(*args)
            self.assertEqual(invoke.call_count, 3)
        self.assertEqual(check_results(self.out)["coverage"]["complete_rows"], 2)
        with (
            patch("prottimbre.doctor.check", return_value=[]),
            patch("prottimbre.adapters.external", side_effect=OSError("dummy external failure")),
        ):
            self.run_cli(
                "doctor",
                "--smoke-test",
                self.root / "failed",
                "--config",
                EX / "models.json",
                status=2,
            )
        self.assertEqual(len(check_results(self.root / "failed")["failed_tools"]), 3)

    def test_preflight_failure_does_not_start_models(self):
        with (
            patch("prottimbre.doctor.check", return_value=["missing"]),
            patch("prottimbre.engine.invoke", side_effect=AssertionError),
        ):
            self.run_cli("doctor", "--smoke-test", self.out, status=2)
        self.assertFalse(self.out.exists())

    def test_paired_report_survives_accidental_output_reuse(self):
        pdb = self.root / "fixture.pdb"
        fixture(pdb)
        fasta = self.root / "reference.fasta"
        fasta.write_text(">probe\nAAAAAA\n")
        args = ("assess", "--fasta", fasta, "-o", self.out)
        self.run_cli(*args, "--structure", pdb)
        manifest = json.loads((self.out / "manifest.json").read_text())
        self.assertEqual(manifest["input_type"], "paired")
        snapshot = {p: p.read_bytes() for p in self.out.iterdir()}
        self.assertIn("residues.tsv", self.run_cli(*args, status=1))
        self.assertEqual(snapshot, {p: p.read_bytes() for p in self.out.iterdir()})
        check_results(self.out)

    def test_reject_cache_collision_before_write(self):
        fasta = EX / "proteins.fasta"
        for cache in (
            fasta,
            self.out / "manifest.json",
            self.out / "properties.tsv",
            self.out / "stoic.log",
        ):
            with self.subTest(cache=cache):
                self.run_cli("assess", "--fasta", fasta, "-o", self.out, "--cache", cache, status=1)
                self.assertFalse(self.out.exists())

    def test_output_log_cannot_alias_an_input(self):
        self.out.mkdir()
        fasta = self.root / "input.fa"
        fasta.write_text(">probe\nACDEFGHIKL\n")
        log = self.out / "netsolp.log"
        log.symlink_to(fasta)
        self.run_cli("assess", "--fasta", fasta, "-o", self.out, status=1)
        self.assertEqual(fasta.read_text(), ">probe\nACDEFGHIKL\n")
        self.assertFalse((self.out / "cache.sqlite").exists())
