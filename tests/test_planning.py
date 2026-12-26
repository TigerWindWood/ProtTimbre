"""Preview applicability, respect condition boundaries, and retry failed refreshes."""

import io
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from test_structure import fixture, table
from test_suite import EX

from prottimbre.cli import build_parser, main
from prottimbre.doctor import check
from prottimbre.inputs import configure


class Planning(unittest.TestCase):
    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.root = Path(root.name)
        self.fasta = self.root / "sequences.fa"
        self.fasta.write_text(">a\nAAAAAA\n>b\nCCCCCC\n>c\nAAAAAA\n")
        self.out = self.root / "report"
        self.config = EX / "models.json"

    def assess(self, *args, code=0):
        stream = io.StringIO()
        with redirect_stdout(stream), redirect_stderr(stream):
            status = main(list(map(str, ["assess", "--fasta", self.fasta, "-o", self.out, *args])))
        self.assertEqual(status, code, stream.getvalue())
        return stream.getvalue()

    def test_preview_counts_distinct_requests_and_conditions_without_writes(self):
        m = self.root / "conditions.tsv"
        m.write_text("job\tchain\tmode\nc\tA\tCell\n")
        args = ("--dry-run", "--config", self.config, "--require-all")
        with patch("prottimbre.engine.invoke", side_effect=AssertionError):
            missing = self.assess(*args, code=3)
            self.assertIn("needs_ecoli_host=3", missing)
            self.assertIn("needs_growth_c_and_mode=3", missing)
            self.assertIn("Eligible endpoints 6/15", missing)
            full = self.assess(
                *args, "--host", "ecoli", "--growth-c", 25, "--mode", "Lysate", "--metadata", m
            )
            self.assertIn("netsolp: 3/3 eligible, requests=2, batches=1", full)
            self.assertIn("deepstabp: 3/3 eligible, requests=3, batches=2", full)
            self.assertIn("Eligible endpoints 15/15", full)
            self.assertIn("Eligible endpoints 3/15", self.assess("--dry-run"))
        self.assertFalse(self.out.exists())

    def test_preview_checks_paired_sequences_without_surfaces_or_sqlite(self):
        pdb = self.root / "structure.pdb"
        fixture(pdb)
        args = ("--dry-run", "--structure", pdb, "--cache", self.root / "nested/cache.sqlite")
        with (
            patch("prottimbre.structure.compute", side_effect=AssertionError),
            patch("sqlite3.connect", side_effect=AssertionError),
        ):
            self.fasta.write_text(">a\nAAAAAA\n")
            self.assertIn("Eligible endpoints 1/5", self.assess(*args))
            self.fasta.write_text(">a\nACAAAA\n")
            self.assertIn("sequence mismatch", self.assess(*args, code=1))
        self.assertFalse(self.out.exists())
        self.assertFalse((self.root / "nested").exists())

    def test_failed_refresh_retries_only_the_affected_sequence_and_condition(self):
        args = ("--config", self.config, "--only", "deepstabp", "--growth-c", "25")
        requests = []

        def predict(name, config, batch, out):
            requests.append((config["mode"], list(batch.values())))
            return [(key, {"Tm_C": float(len(requests))}) for key in batch]

        with patch("prottimbre.engine.invoke", side_effect=predict):
            self.assess(*args, "--mode", "Cell")
            self.assess(*args, "--mode", "Lysate")
            data = self.fasta.read_text()
            self.fasta.write_text(">a\nAAAAAA\n")
            with patch("prottimbre.engine.invoke", side_effect=OSError("interrupted")):
                self.assess(*args, "--mode", "Cell", "--refresh", code=2)
            self.fasta.write_text(data)
            self.assess(*args, "--mode", "Lysate")
            log = self.assess(*args, "--mode", "Cell")
        self.assertEqual(len(requests), 3)
        self.assertEqual(requests[-1], ("Cell", ["AAAAAA"]))
        self.assertIn("running requests 1-1 of 1", log)
        rows = table(self.out / "properties.tsv")
        self.assertEqual([r["Tm_C"] for r in rows], ["3.0", "1.0", "3.0"])
        stats = json.loads((self.out / "manifest.json").read_text())["stats"]["deepstabp"]
        self.assertEqual(stats["cache_hits"], 1)
        self.assertGreaterEqual(stats["elapsed_seconds"], 0)

    def test_failed_surface_refresh_also_invalidates_old_entry(self):
        self.fasta.write_text(">a\nAAAAAA\n")
        pdb = self.root / "structure.pdb"
        fixture(pdb)
        self.assess("--structure", pdb)
        with patch("prottimbre.structure.compute", side_effect=ValueError("invalid")):
            self.assess("--structure", pdb, "--refresh", code=1)
            self.assess("--structure", pdb, code=1)
        self.assess("--structure", pdb)
        self.assertEqual(
            json.loads((self.out / "manifest.json").read_text())["structure"]["cache_hits"], 0
        )

    def test_executables_are_relative_to_config_and_keep_venv_symlinks(self):
        folder = self.root / "portable"
        folder.mkdir()
        config = folder / "config.json"
        settings = json.loads(self.config.read_text())
        (folder / "venv").mkdir()
        link = folder / "venv" / "python"
        link.symlink_to(sys.executable)
        settings["netsolp"].update(python="./venv/python", server="../server")
        config.write_text(json.dumps(settings))
        args = build_parser().parse_args(["doctor", "--config", str(config)])
        parsed = configure(args)
        self.assertEqual(parsed["netsolp"]["python"], str(link))
        self.assertEqual(parsed["netsolp"]["server"], str(self.root / "server"))

    def test_stoic_model_paths_and_hub_ids(self):
        config = self.root / "models.json"
        settings = json.loads(self.config.read_text())
        args = build_parser().parse_args(["doctor", "--config", str(config)])
        with patch.dict(os.environ, {"MODEL_ROOT": str(self.root)}):
            for model, expected in [
                ("$MODEL_ROOT/stoic", str(self.root / "stoic")),
                ("~/stoic", str(Path.home() / "stoic")),
                ("PickyBinders/stoic", "PickyBinders/stoic"),
            ]:
                settings["stoic"]["model"] = model
                config.write_text(json.dumps(settings))
                self.assertEqual(configure(args)["stoic"]["model"], expected)
            for model in ["", None, "$MISSING_PROTTIMBRE_ROOT/stoic", "./model"]:
                settings["stoic"]["model"] = model
                config.write_text(json.dumps(settings))
                with self.assertRaises(ValueError):
                    configure(args)

    def test_net_preflight_checks_alphabet_dependency(self):
        config = json.loads(self.config.read_text())["netsolp"]
        config["python"] = sys.executable
        with patch("prottimbre.doctor.subprocess.run") as run:
            run.return_value.returncode = 0
            run.return_value.stdout = "esm\n"
            self.assertIn("missing packages esm (fair-esm)", list(check("netsolp", config)))
            self.assertIn("'esm'", run.call_args.args[0][-1])
