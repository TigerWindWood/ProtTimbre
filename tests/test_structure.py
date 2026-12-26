"""Artificial coordinates test data handling and geometry, not protein quality."""

import csv
import gzip
import io
import json
import random
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import gemmi

from prottimbre.adapters import aggregate
from prottimbre.cli import main
from prottimbre.common import digest
from prottimbre.structure import hotspot_mask
from prottimbre.verify import check_results


def fixture(path, two=False, alpha_only=False, missing=False):
    lines = []
    serial = 0
    for letter in "AB" if two else "A":
        lines.append(f"SEQRES   1 {letter}    6  ALA ALA ALA ALA ALA ALA")
    for letter in "AB" if two else "A":
        for i in range(1, 7):
            if missing and i == 3:
                continue
            for atom, x, y in [
                ("N", -1.25, 0),
                ("CA", 0, 0),
                ("C", 1.22, 0.5),
                ("O", 1.55, 1.65),
                ("CB", 0, -1.50),
            ]:
                if alpha_only and atom != "CA":
                    continue
                serial += 1
                z = 0.0 if letter == "A" else 4.0
                x += i * 3.8
                lines.append(
                    f"ATOM  {serial:5d} {(' ' + atom):4s} ALA {letter}{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{84.0:6.2f}          {atom[0]:>2s}  "
                )
        lines.append("TER")
    path.write_text("\n".join(lines + ["END"]) + "\n")


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Geometry(unittest.TestCase):
    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.base = Path(root.name)
        self.pdb = self.base / "probe.pdb"
        self.dest = self.base / "result"

    def execute(self, *args, code=0):
        log = io.StringIO()
        with redirect_stdout(log), redirect_stderr(log):
            result = main(list(map(str, [*args, "-o", self.dest])))
        self.assertEqual(result, code, log.getvalue())

    def runstructure(self, path, *more, code=0):
        self.execute("assess", "--structure", path, *more, code=code)
        if not code:
            return table(self.dest / "properties.tsv")

    def test_partner_shielding_and_chain_selection(self):
        fixture(self.pdb, two=True)
        rows = self.runstructure(self.pdb)
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["seq_sha256"], rows[1]["seq_sha256"])
        for row in rows:
            self.assertGreater(float(row["buried_by_partners_A2"]), 0)
            self.assertLess(float(row["sasa_assembly_A2"]), float(row["sasa_isolated_A2"]))
            self.assertEqual(row["mean_CA_pLDDT"], "")
            self.assertEqual(row["structure_status"], "ok")
        b = self.runstructure(self.pdb, "--chain", "B")[0]
        self.assertEqual(b["buried_by_partners_A2"], rows[1]["buried_by_partners_A2"])
        manifest = json.loads((self.dest / "manifest.json").read_text())
        self.assertEqual(manifest["input_type"], "structure")
        self.assertEqual(manifest["structure"]["cache_hits"], 1)
        self.assertEqual(len(table(self.dest / "residues.tsv")), 6)

    def test_verify_multichain_residue_counts(self):
        fixture(self.pdb, two=True)
        self.runstructure(self.pdb)
        self.assertEqual(check_results(self.dest)["coverage"]["rows"], 2)
        path = self.dest / "residues.tsv"
        path.write_text("".join(path.read_text().splitlines(keepends=True)[:-1]))
        manifest = self.dest / "manifest.json"
        data = json.loads(manifest.read_text())
        data["sha256"]["residues.tsv"] = digest(path.read_text())
        manifest.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "residue counts"):
            check_results(self.dest)

    def test_mmcif_plddt_gz(self):
        fixture(self.pdb)
        cif = self.base / "probe.cif"
        st = gemmi.read_structure(str(self.pdb))
        st.setup_entities()
        st.assign_label_seq_id()
        st.make_mmcif_document().write_file(str(cif))
        compressed = self.base / "probe.cif.gz"
        compressed.write_bytes(gzip.compress(cif.read_bytes()))
        a = self.runstructure(self.pdb)[0]
        b = self.runstructure(compressed, "--plddt")[0]
        self.assertEqual(float(b["mean_CA_pLDDT"]), 84.0)
        self.assertEqual(a["sasa_assembly_A2"], b["sasa_assembly_A2"])
        self.assertEqual(float(b["buried_by_partners_A2"]), 0)
        self.assertEqual(a["length"], "6")

    def test_partial_coordinates_retain_sequence(self):
        fixture(self.pdb, missing=True)
        row = self.runstructure(self.pdb)[0]
        self.assertEqual(row["structure_status"], "partial")
        self.assertEqual(row["length"], "6")
        self.assertEqual(row["observed_residues"], "5")
        self.assertEqual(
            [r["seq_position"] for r in table(self.dest / "residues.tsv")],
            ["1", "2", "4", "5", "6"],
        )

    def test_no_surface_from_ca_only(self):
        fixture(self.pdb, alpha_only=True)
        row = self.runstructure(self.pdb)[0]
        self.assertEqual(row["sasa_assembly_A2"], "")
        self.assertEqual(row["structure_status"], "insufficient_atoms")

    def test_pairing(self):
        fixture(self.pdb, two=True)
        fa = self.base / "reference.fasta"
        fa.write_text(">sample\nAAAAAA\n")
        self.runstructure(self.pdb, "--fasta", fa, code=1)
        b = self.runstructure(self.pdb, "--fasta", fa, "--chain", "B")[0]
        self.assertEqual((b["job"], b["chain"]), ("sample", "B"))
        fa.write_text(">sample\nCAAAAA\n")
        self.runstructure(self.pdb, "--fasta", fa, "--chain", "B", code=1)

    def test_pairing_by_fasta_id(self):
        fixture(self.pdb)
        fixture(self.base / "second_model.pdb")
        fa = self.base / "references.fasta"
        fa.write_text(">second\nAAAAAA\n>probe\nAAAAAA\n")
        rows = self.runstructure(self.base, "--fasta", fa)
        self.assertEqual([row["job"] for row in rows], ["second", "probe"])
        fa.write_text(">second\nAAAAAA\n>probe\nCAAAAA\n")
        self.runstructure(self.base, "--fasta", fa, code=1)

    def test_aggregation_mask_matches_protpy_counts(self):
        rng = random.Random(17)
        for n in (5, 75, 76, 175, 176, 300, 301, 500):
            s = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(n))
            mask = hotspot_mask(s)
            n_hot = sum(flag and (i == 0 or not mask[i - 1]) for i, flag in enumerate(mask))
            self.assertEqual(n_hot, dict(aggregate({"seq": s}))["seq"]["nHS"])

    def test_paired_benchmark(self):
        scores = self.base / "scores.tsv"
        labels = self.base / "labels.tsv"
        scores.write_text("job\tchain\tx\ty\na\tA\t0\t1\nb\tA\t1\t0\nc\tA\t1\t\n")
        labels.write_text("job\tchain\tlabel\na\tA\t0\nb\tA\t1\nc\tA\t0\n")
        self.execute(
            "benchmark",
            "--score",
            "x",
            "--baseline",
            "y",
            "--task",
            "binary",
            "--predictions",
            scores,
            "--labels",
            labels,
        )
        j = json.loads(self.dest.read_text())
        self.assertEqual(j["n_used"], 2)
        self.assertEqual(j["excluded"]["no_baseline"], 1)
        self.assertEqual(j["score_minus_baseline"]["auroc"], 1)
