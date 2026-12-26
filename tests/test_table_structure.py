"""Compact structural comparisons use synthetic monomers and mocked external scores."""

import gzip
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import gemmi
import test_suite
from test_structure import fixture
from test_suite import EX, table

from prottimbre.cli import main
from prottimbre.structure_scores import score_pairs


class StructureTable(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.source = self.root / "structures"
        self.source.mkdir()
        self.model = self.source / "first.pdb"
        fixture(self.model)
        self.cfg = self.root / "config.json"
        obj = json.loads((EX / "models.json").read_text())
        obj["netsolp"]["model"] = "Distilled"
        self.cfg.write_text(json.dumps(obj))

    def invoke(self, *args, code=0, config=None):
        output = self.root / f"table{len(list(self.root.glob('table*.tsv')))}.tsv"
        cmd = [
            "table",
            "--config",
            config or self.cfg,
            "--host",
            "ecoli",
            "--growth-c",
            "25",
            "--mode",
            "Both",
            "-o",
            output,
            *args,
        ]
        stream = io.StringIO()
        with (
            redirect_stdout(stream),
            redirect_stderr(stream),
            patch(
                "prottimbre.adapters.external", side_effect=test_suite.Pipeline.synthetic_external
            ),
        ):
            status = main(list(map(str, cmd)))
        self.assertEqual(status, code, stream.getvalue())
        if "--dry-run" in args or code == 1:
            self.assertFalse(output.exists())
            return stream.getvalue()
        self.assertNotIn(str(self.root), output.read_text())
        return table(output)

    def test_structure_only_and_unchanged_fasta(self):
        inp = self.root / "ref.fa"
        inp.write_text(">first\nAAAAAA\n")
        fasta = self.invoke("--fasta", inp, "--require-all")[0]
        self.assertNotIn("ensemble_seq", fasta)
        self.assertNotIn("structure_status", fasta)
        row = self.invoke("--structure", self.source, "--plddt", "--require-all")[0]
        self.assertEqual({k: row[k] for k in fasta}, fasta)
        self.assertEqual(row["chain"], "A")
        self.assertEqual(row["structure_status"], "ok")
        self.assertEqual(row["mean_CA_pLDDT"], "84.0")
        self.assertEqual(float(row["netsolp_calibrated_seq"]), score_pairs(fasta, {})["net_lr"])
        self.assertTrue(row["netsolp_calibrated_3d"])
        self.assertEqual(row["issues"], "")
        self.assertNotIn("ensemble_seq", row)
        self.assertEqual(list(self.source.iterdir()), [self.model])

    def test_compressed_cif_and_ensemble_pair(self):
        obj = gemmi.read_structure(str(self.model))
        obj.setup_entities()
        with gzip.open(self.root / "example.cif.gz", "wt") as gz:
            gz.write(obj.make_mmcif_document().as_string())

        def solve(config, records, sequences, settings):
            self.assertEqual(list(sequences.values()), ["AAAAAA"])
            for record in records:
                record.update(
                    solubility=0.73,
                    oracle_sol=0.61,
                    plm_sol=0.42,
                    protein_sol=0.56,
                    wh_margin=-0.27,
                )
            return {}

        with patch("prottimbre.table.solve", side_effect=solve):
            row = self.invoke(
                "--structures", self.root, "--solubility-config", EX / "solubility.json"
            )[0]
        geom = dict(
            hp=1,
            ch=0,
            patch=float(row["hydrophobic_patch_fraction"]),
            compact=float(row["normalized_Rg_A"]),
            contacts=0,
        )
        values = score_pairs(row, geom)
        self.assertEqual(row["job"], "example")
        self.assertEqual(float(row["ensemble_seq"]), values["stack"])
        self.assertEqual(float(row["ensemble_3d"]), values["stack_3d"])
        self.assertNotIn("mean_CA_pLDDT", row)

    def test_cache_does_not_transfer_geometry_to_a_missing_side_chain(self):
        cache = self.root / "cache.sqlite"
        args = ("--structure", self.source, "--cache", cache, "--require-all")
        first = self.invoke(*args)[0]
        self.model.write_text(
            "\n".join(line for line in self.model.read_text().splitlines() if " CB " not in line)
            + "\n"
        )
        with patch("prottimbre.engine.invoke", side_effect=AssertionError):
            second = self.invoke(*args, code=3)[0]
        self.assertEqual(first["netsolp_calibrated_seq"], second["netsolp_calibrated_seq"])
        self.assertFalse(second["netsolp_calibrated_3d"])
        self.assertIn("structure=missing_atoms", second["issues"])
        self.assertEqual(second["Tm_Cell_C"], first["Tm_Cell_C"])

    def test_multichain_and_identity_guard(self):
        fixture(self.model, two=True)
        self.assertIn("--chain", self.invoke("--structure", self.source, code=1))
        args = ("--structure", self.model, "--chain", "B")
        self.assertEqual(self.invoke(*args)[0]["chain"], "B")
        fasta = self.root / "ref.fa"
        fasta.write_text(">name\nAAAAAV\n")
        self.assertIn("sequence mismatch", self.invoke(*args, "--fasta", fasta, code=1))
        fasta.write_text(">name\nAAAAAA\n")
        self.assertEqual(self.invoke(*args, "--fasta", fasta)[0]["job"], "name")
        self.assertIn(
            "missing chain", self.invoke("--structure", self.model, "--chain", "Q", code=1)
        )

    def test_duplicate_sequence_distinct_status_and_order(self):
        fixture(self.source / "second.pdb", missing=True)
        rows = self.invoke("--structure", self.source, "--require-all", code=3)
        self.assertEqual([r["job"] for r in rows], ["first", "second"])
        self.assertEqual(rows[0]["netsolp_calibrated_seq"], rows[1]["netsolp_calibrated_seq"])
        self.assertTrue(rows[0]["netsolp_calibrated_3d"])
        self.assertFalse(rows[1]["netsolp_calibrated_3d"])
        self.assertIn("missing_residues", rows[1]["issues"])

    def test_distilled_only(self):
        row = self.invoke(
            "--structure", self.source, "--require-all", config=EX / "models.json", code=3
        )[0]
        self.assertTrue(row["solubility"])
        self.assertFalse(row["netsolp_calibrated_seq"])
        self.assertFalse(row["netsolp_calibrated_3d"])
        self.assertIn("requires_distilled", row["issues"])

    def test_dry_run_no_surface_no_models_no_writes(self):
        cache = self.root / "cache.sqlite"
        args = ("--structure", self.source, "--dry-run", "--require-all", "--cache", cache)
        with (
            patch("prottimbre.geometry.describe", side_effect=AssertionError),
            patch("prottimbre.engine.invoke", side_effect=AssertionError),
        ):
            self.assertIn("1/1 complete chains", self.invoke(*args))
            fixture(self.model, alpha_only=True)
            self.assertIn("0/1 complete chains", self.invoke(*args, code=3))
        self.assertFalse(cache.exists())
        self.assertIn(
            "Cache path", self.invoke("--structure", self.source, "--cache", self.model, code=1)
        )
        self.assertIn("Supply", self.invoke(code=1))
