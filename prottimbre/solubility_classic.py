"""Revised Wilkinson–Harrison discriminant and Manchester Protein-Sol QuerySol."""

import csv
import hashlib
import io
import math
import os
import subprocess
import tempfile
import zipfile
from pathlib import Path

from .common import AA, digest, require

PROTEIN_SOL_SHA256 = "4df32c61fca53adcb2394a528babd1ad85cb5c551bf7bd1c56d134097fb2b1b8"
_PREFIX = "protein-sol-sequence-prediction-software/"
_FILES = (
    "multiple_prediction_wrapper_export.sh",
    "fasta_seq_reformat_export.pl",
    "seq_compositions_perc_pipeline_export.pl",
    "server_prediction_seq_export.pl",
    "seq_props_ALL_export.pl",
    "profiles_gather_export.pl",
    "seq_reference_data.txt",
    "ss_propensities.txt",
)


def wh_margin(seq: str) -> float:
    """Return 1.71 − CV. Positive favors soluble, zero is undetermined.

    Harrison, inNovations 11 (2000), p. 4, Table 1 footnote.
    """
    require(seq and set(seq) <= AA, "Wilkinson-Harrison requires standard amino acids")
    n = len(seq)
    turns = sum(seq.count(aa) for aa in "NGPS")
    charge = seq.count("R") + seq.count("K") - seq.count("D") - seq.count("E")
    # Evaluate CV = 15.43 turns/n − 29.56 |charge/n − 0.03| exactly at the boundary.
    cv_num = 154300 * turns - 2956 * abs(100 * charge - 3 * n)
    return (17100 * n - cv_num) / (10000 * n)


def _query_sol(path: Path, names: dict[str, str]) -> dict[str, float]:
    scores = {}
    with path.open(encoding="ascii", newline="") as stream:
        for row in csv.reader(stream, skipinitialspace=True):
            if not row or row[0] != "SEQUENCE PREDICTIONS":
                continue
            require(len(row) == 6, "Malformed Protein-Sol prediction row")
            key = row[1]
            require(
                key in names and names[key] not in scores, "Unknown or duplicate Protein-Sol ID"
            )
            try:
                percent, scaled, population, pi = map(float, row[2:])
            except ValueError as exc:
                raise ValueError("Non-numeric Protein-Sol output") from exc
            # The auxiliary linear estimate can exceed 100. QuerySol is the scaled field.
            require(
                all(math.isfinite(x) for x in (percent, scaled, population, pi))
                and 0 <= scaled <= 1
                and 0 <= population <= 1
                and 0 <= pi <= 14,
                "Invalid Protein-Sol output",
            )
            scores[names[key]] = scaled
    require(scores.keys() == set(names.values()), "Protein-Sol did not return every input")
    return scores


def protein_sol(batch: dict[str, str], archive: Path) -> dict[str, float]:
    """Run the checksum-pinned upstream Perl pipeline for a batch keyed by sequence SHA-256."""
    if not batch:
        return {}
    for sid, seq in batch.items():
        require(
            len(seq) >= 21 and set(seq) <= AA,
            "Protein-Sol requires at least 21 standard amino acids",
        )
        require(sid == digest(seq), "Protein-Sol input sequence SHA-256 mismatch")
    blob = archive.read_bytes()
    require(
        hashlib.sha256(blob).hexdigest() == PROTEIN_SOL_SHA256, "Protein-Sol ZIP checksum mismatch"
    )

    # Upstream rewrites its input and uses fixed filenames. Only unpack the required files.
    with tempfile.TemporaryDirectory(prefix="protein-sol-") as tmp:
        folder = Path(tmp)
        with zipfile.ZipFile(io.BytesIO(blob)) as bundle:
            for name in _FILES:
                (folder / name).write_bytes(bundle.read(_PREFIX + name))
        names = {f">row{k:08d}": sid for k, sid in enumerate(batch)}
        with (folder / "input.fa").open("w", encoding="ascii") as stream:
            for name, sid in names.items():
                stream.write(f"{name}\n{batch[sid]}\n")
        subprocess.run(
            ["bash", "-e", _FILES[0], "input.fa"],
            cwd=folder,
            env={"PATH": os.defpath, "LC_ALL": "C"},
            check=True,
            stdout=subprocess.DEVNULL,
        )
        log = (folder / "blah.txt").read_text(encoding="ascii")
        require("stopping" not in log.lower(), "Protein-Sol reported a processing error")
        return _query_sol(folder / "seq_prediction.txt", names)
