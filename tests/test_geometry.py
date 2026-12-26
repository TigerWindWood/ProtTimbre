"""Geometry tests using artificial coordinates only."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from prottimbre import geometry
from prottimbre.structure import HEAVY, parse


def records(seq="AAA", terminal=False):
    """Synthetic single-chain PDB with accessible side chains along a line."""
    names = {"A": "ALA", "G": "GLY", "D": "ASP"}
    backbone = {"N": (-1.25, 0), "CA": (0, 0), "C": (1.22, 0.5), "O": (1.55, 1.65)}
    rows = []
    for i, code in enumerate(seq, 1):
        atoms = dict(backbone)
        if code != "G":
            atoms["CB"] = (0, -1.5)
        if code == "D":
            atoms.update(CG=(0.5, -2.7), OD1=(1.8, -3.1), OD2=(-0.4, -3.8))
        if terminal and i == len(seq):
            atoms["OXT"] = (2.2, -0.3)
        for name, (x, y) in atoms.items():
            rows.append(
                f"ATOM  {len(rows) + 1:5d} {(' ' + name):4s} {names[code]} A{i:4d}    "
                f"{x + i * 3.8:8.3f}{y:8.3f}{0.0:8.3f}{1.0:6.2f}{80.0:6.2f}          {name[0]:>2s}"
            )
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "test.pdb"
        path.write_text("\n".join(rows + ["TER", "END", ""]))
        return parse(path)[1]["A"][3]


class GeometryTest(unittest.TestCase):
    def test_complete_chain_and_ignored_oxt(self):
        rec = records(terminal=True)
        last = rec[-1][-1]
        last["CB"].sasa = 123
        parent = last.parent
        with patch.object(geometry.ShrakeRupley, "compute", side_effect=AssertionError):
            self.assertEqual(geometry.check("AAA", rec), "ok")
        features, status = geometry.describe("AAA", rec)
        self.assertEqual(status, "ok")
        self.assertEqual((features, status), geometry.describe("AAA", records()))
        self.assertEqual(set(features), {"hp", "ch", "patch", "compact", "contacts"})
        self.assertAlmostEqual(features["hp"], 1.0)
        self.assertAlmostEqual(features["ch"], 0.0)
        self.assertAlmostEqual(features["patch"], 1.0)
        self.assertAlmostEqual(features["compact"], 3.8 * (2 / 3) ** 0.5 / 3 ** (1 / 3))
        self.assertEqual(features["contacts"], 0.0)
        self.assertIn("OXT", last)
        self.assertIs(parent, last.parent)
        self.assertEqual(last["CB"].sasa, 123)
        self.assertFalse(hasattr(last["CA"], "sasa"))

    def test_mixed_surface(self):
        features, status = geometry.describe("AGD", records("AGD"))
        self.assertEqual(status, "ok")
        self.assertTrue(0 < features["ch"] < 1)
        self.assertAlmostEqual(features["hp"] + features["ch"], 1)
        self.assertAlmostEqual(features["patch"], features["hp"])
        self.assertEqual({k: len(v) for k, v in geometry._HEAVY.items()}, HEAVY)

    def test_inclusive_cutoffs(self):
        # The only qualifying patch center is charged and includes both
        # hydrophobic residues, exactly 10 Å away on opposite sides.
        ca = np.zeros((7, 3))
        ca[:, 0] = [-10, 0, 10, 30, 50, 70, -2]
        area = np.array([4, 5, 4, 0, 0, 0, 0])
        hydro = np.array([True, False, True, False, False, False, False])
        self.assertEqual(geometry._distances(ca, area, hydro), (8 / 13, 2 / 7))

    def assert_skipped(self, seq, rec, reason):
        self.assertEqual(geometry.check(seq, rec), reason)
        self.assertEqual(geometry.describe(seq, rec), ({}, reason))

    def test_unusable_sequence(self):
        rec = records()
        self.assert_skipped("AAAA", rec, "missing_residues")
        self.assert_skipped("AXA", rec, "nonstandard")
        self.assert_skipped("AGA", rec, "sequence_mismatch")
        self.assert_skipped("A", rec[:1], "too_short")
        self.assert_skipped("GGG", records("GGG"), "no_exposed_sidechain")
        rec[0] = (1, *rec[0][1:])
        rec[1] = (3, *rec[1][1:])
        self.assert_skipped("AAA", rec, "missing_residues")

    def test_incomplete_or_abnormal_atoms(self):
        rec = records("ADA")
        rec[1][3].detach_child("OD2")
        self.assert_skipped("ADA", rec, "missing_atoms")
        rec = records()
        rec[0][3].detach_child("N")
        self.assert_skipped("AAA", rec, "missing_atoms")
        rec = records()
        rec[1][3]["CB"].element = "S"
        self.assert_skipped("AAA", rec, "unexpected_atom")
        rec = records()
        rec[1][3]["CB"].coord[0] = np.nan
        self.assert_skipped("AAA", rec, "invalid_coordinates")

    def test_peptide_and_trace_breaks(self):
        for index, name in ((0, "CA"), (1, "N")):
            rec = records("AAAAA")
            rec[index][3][name].coord[2] += 5
            self.assert_skipped("AAAAA", rec, "chain_break")
