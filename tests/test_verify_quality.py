"""Exercise semantic checks even when all archived checksums match."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import test_suite
from test_structure import fixture, table
from test_suite import EX

from prottimbre.cli import main
from prottimbre.common import digest
from prottimbre.reports import tsv
from prottimbre.verify import check_results


class VerifyQuality(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.out = self.root / "results"

    def assess(self, *args):
        with redirect_stdout(io.StringIO()):
            status = main(list(map(str, ["assess", *args, "-o", self.out])))
        self.assertEqual(status, 0)
        check_results(self.out)

    def replace_table(self, name, rows):
        text = tsv(rows, list(rows[0]))
        (self.out / name).write_text(text)
        path = self.out / "manifest.json"
        manifest = json.loads(path.read_text())
        manifest["sha256"][name] = digest(text)
        path.write_text(json.dumps(manifest))

    def test_duplicate_position_can_mask_missing_residue(self):
        pdb = self.root / "sample.pdb"
        fixture(pdb, missing=True)
        self.assess("--structure", pdb)
        rows = table(self.out / "residues.tsv")
        rows[1] = rows[0]
        self.replace_table("residues.tsv", rows)
        with self.assertRaisesRegex(ValueError, "residue position"):
            check_results(self.out)

    def test_auxiliary_outputs_follow_tool_status(self):
        self.assess("--fasta", EX / "proteins.fasta")
        rows = table(self.out / "properties.tsv")
        for key, value in [
            ("charge", ""),
            ("nHS", "-1"),
            ("top1_score", "0.8"),
            ("descriptors_status", "failed"),
            ("GRAVY", "inf"),
        ]:
            with self.subTest(key=key):
                self.replace_table("properties.tsv", [{**rows[0], key: value}, *rows[1:]])
                with self.assertRaises(ValueError):
                    check_results(self.out)

    def test_invalid_scores_even_when_evidence_agrees(self):
        with patch(
            "prottimbre.adapters.external", side_effect=test_suite.Pipeline.synthetic_external
        ):
            self.assess(
                "--fasta", EX / "proteins.fasta", "--host", "ecoli", "--config", EX / "models.json"
            )
        rows = table(self.out / "properties.tsv")
        evidence = table(self.out / "biophysics.tsv")
        for row in rows:
            row["solubility"] = "1.1"
        for observation in evidence:
            if observation["property"] == "solubility":
                observation["value"] = "1.1"
        self.replace_table("properties.tsv", rows)
        self.replace_table("biophysics.tsv", evidence)
        with self.assertRaisesRegex(ValueError, "netsolp"):
            check_results(self.out)

    def test_stoic_reconciles_rounded_top_candidate(self):
        with patch(
            "prottimbre.adapters.external", side_effect=test_suite.Pipeline.synthetic_external
        ):
            self.assess("--fasta", EX / "proteins.fasta", "--config", EX / "models.json")
        rows = table(self.out / "properties.tsv")
        rows[0]["top1_score"] = "0.6123456789"
        rows[0]["top3"] = "1x=0.6123457,2x=0.25"
        self.replace_table("properties.tsv", rows)
        check_results(self.out)
        for candidates in ["1x=0.4", "2x=0.6123457", "1x=0.6123457,1x=0.2", "1x=0.6123457,2x=0.5"]:
            with self.subTest(candidates=candidates):
                rows[0]["top3"] = candidates
                self.replace_table("properties.tsv", rows)
                with self.assertRaisesRegex(ValueError, "stoic"):
                    check_results(self.out)
