"""Compare both archived crambin runs with the published example. No inference."""

import argparse
import csv
from pathlib import Path

from prottimbre.common import read_json, require
from prottimbre.verify import check_results

PDB_SHA256 = "69ededc142233d73ac461542cf9bece7269e641202ceeff642194ef3486e3d62"


def table(path):
    with path.open(encoding="utf-8", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t", strict=True))


def check(root):
    reference = table(Path(__file__).with_name("exposure.tsv"))
    require(len(reference) == 46, "Expected 46 reference residues")
    for name, points, percent, ile25 in (
        ("default", 100, "25.48", "96.61"),
        ("dense", 960, "25.77", "98.50"),
    ):
        folder = root / name
        result = check_results(folder)
        coverage = result["coverage"]
        require(
            not result["failed_tools"]
            and coverage["predicted"] == 1
            and coverage["by_property"]["aggregation"]["predicted"] == 1,
            f"{name} should have one aggregation prediction",
        )
        metadata = read_json(folder / "manifest.json")
        require(metadata["measurement_rows"] == 0, f"{name} includes experimental records")
        require(metadata["structure"]["sphere_points"] == points, f"{name} sampling mismatch")
        (chain,) = table(folder / "properties.tsv")
        require(chain["structure_sha256"] == PDB_SHA256, f"{name} coordinate snapshot mismatch")
        observed = table(folder / "residues.tsv")
        for actual, published in zip(observed, reference, strict=True):
            for key, expected in published.items():
                value = actual[key]
                if key.endswith("_A2"):
                    if name == "dense":
                        continue  # Only the default table is available at residue resolution.
                    value = format(float(value), ".3f")
                require(
                    value == expected, f"{name} residue {published['seq_position']} {key} differs"
                )
        for pos, expected in [(25, ile25), (26, "0.00")]:
            area = float(observed[pos - 1]["sc_assembly_A2"])
            require(f"{area:.2f}" == expected, f"{name} side-chain area differs at {pos}")
        fraction = float(chain["hotspot_sc_fraction"])
        require(f"{100 * fraction:.2f}" == percent, f"{name} hotspot fraction differs")
        print(f"{name} passed at {points} points per atom. Hotspot surface fraction {percent}%.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Parent of the default and dense directories")
    try:
        check(parser.parse_args().directory)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        parser.error(str(error))
