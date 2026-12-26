"""Check archived reports without calling models or opening a prediction cache."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

from .adapters import validate
from .common import COLUMNS, FIELDS, TOOLS, read_json, require
from .coverage import print_coverage, summarize
from .reports import predicted, validate_measurements


def add_command(sub):
    parser = sub.add_parser("verify", help="Check saved results and show endpoint coverage")
    parser.add_argument("directory", type=Path, help="Existing assessment output directory")
    parser.add_argument("--json", action="store_true", help="Write the summary to standard output")
    parser.add_argument("--require-all", action="store_true", help="Return 3 for partial coverage")
    parser.set_defaults(func=verify)


def checked_table(path, checksum):
    require(path.is_file() and not path.is_symlink(), f"Missing or unsafe file {path.name}")
    sha = hashlib.sha256()
    with path.open("rb") as fp:
        for block in iter(lambda: fp.read(1024 * 1024), b""):
            sha.update(block)
    require(sha.hexdigest() == checksum, f"SHA-256 mismatch for {path.name}")
    with path.open(encoding="utf-8", newline="") as fp:
        reader = csv.DictReader(fp, delimiter="\t", strict=True)
        header = reader.fieldnames or []
        require(header and len(header) == len(set(header)), f"Invalid header in {path.name}")
        if path.name == "biophysics.tsv":
            require(header == COLUMNS, "Invalid evidence header")
        for row in reader:
            require(None not in row and None not in row.values(), f"Ragged row in {path.name}")
            yield row


def check_tool_fields(row, models):
    """Check auxiliary columns as well as the five primary predictions."""
    for tool in TOOLS:
        status = row[tool + "_status"]
        require(
            status and (status != "disabled") == (tool in models),
            f"Inconsistent {tool} status",
        )
        present = status in {"computed", "cached"}
        for key in FIELDS[tool]:
            require(key in row, f"Missing column {key}")
            require((row[key] != "") == present, f"Inconsistent {tool} status and {key} value")
        if not present:
            continue
        record = {key: row[key] for key in FIELDS[tool]}
        try:
            if tool == "stoic":
                record["copies"] = int(record["copies"])
            elif tool == "aggrescan":
                record["nHS"] = int(record["nHS"])
            validate(tool, record)
        except ValueError as error:
            raise ValueError(f"{row['job']} chain {row['chain']}: {tool}: {error}") from error


def check_results(directory):
    path = directory / "manifest.json"
    require(path.is_file() and not path.is_symlink(), "Missing or unsafe manifest.json")
    manifest = read_json(path)
    files = {"properties.tsv", "biophysics.tsv"}
    if manifest["structure"] is not None:
        files.add("residues.tsv")
    else:
        require(not (directory / "residues.tsv").exists(), "Unlisted residues.tsv in run directory")
    hashes = manifest["sha256"]
    require(isinstance(hashes, dict) and set(hashes) == files, "Unexpected manifest file set")

    def table(name):
        return checked_table(directory / name, hashes[name])

    rows = list(table("properties.tsv"))
    require(rows and len(rows) == manifest["rows"], "Inconsistent row count")
    require(
        len({r["seq_sha256"] for r in rows}) == manifest["unique_sequences"],
        "Inconsistent unique sequence count",
    )
    ids = {(r["job"], r["chain"]) for r in rows}
    require(
        len(ids) == len(rows) and all(all(k) for k in ids), "Missing or duplicate job and chain"
    )
    if "residues.tsv" in files:
        lengths = {(r["job"], r["chain"]): int(r["length"]) for r in rows}
        counts = Counter()
        # Reports list observed positions in sequence order, with gaps for missing residues.
        previous = {}
        for residue in table("residues.tsv"):
            tag = residue["job"], residue["chain"]
            position = int(residue["seq_position"])
            require(
                tag in lengths and previous.get(tag, 0) < position <= lengths[tag],
                "Duplicate, out-of-order or invalid residue position",
            )
            previous[tag] = position
            counts[tag] += 1
        expected = {(r["job"], r["chain"]): int(r["observed_residues"]) for r in rows}
        require(dict(counts) == expected, "Inconsistent residue counts by chain")

    def evidence_key(row):
        return tuple(str(row[key]) for key in COLUMNS)

    expected_predictions = Counter()
    for row in rows:
        check_tool_fields(row, manifest["models"])
        values = {k: v for k, v in row.items() if v != ""}
        for obs in predicted(values, manifest["models"]):
            expected_predictions[evidence_key(obs)] += 1

    observations = []
    for row in table("biophysics.tsv"):
        if row["evidence"] == "predicted":
            key = evidence_key(row)
            require(expected_predictions[key] > 0, "Unexpected or inconsistent prediction")
            expected_predictions[key] -= 1
        else:
            observations.append(row)
    require(not any(expected_predictions.values()), "Missing predicted evidence")
    measured = validate_measurements(observations, {r["job"] for r in rows})
    require(len(measured) == manifest["measurement_rows"], "Inconsistent measurement count")
    coverage = summarize(rows, measured)
    totals = {k: v["predicted"] for k, v in coverage["by_property"].items()}
    require(totals == manifest["predictions_per_property"], "Inconsistent endpoint counts")
    if "coverage" in manifest:
        require(coverage == manifest["coverage"], "Inconsistent coverage summary")
    failed = sorted(tool for tool in TOOLS if any(r[tool + "_status"] == "failed" for r in rows))
    return {"verified_files": sorted(files), "coverage": coverage, "failed_tools": failed}


def verify(args):
    result = check_results(args.directory)
    coverage = result["coverage"]
    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        print("File checksums and evidence records agree.")
        print_coverage(coverage)
    if result["failed_tools"]:
        return 2
    if args.require_all and coverage["complete_rows"] != coverage["rows"]:
        return 3
    return 0
