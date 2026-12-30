"""Check archived reports without calling models or opening a prediction cache."""

import csv
import hashlib
import io
import re
from collections import Counter
from pathlib import Path

from .adapters import validate
from .archive import open_report
from .common import COLUMNS, FIELDS, TOOLS, require
from .coverage import combine_coverage, coverage_state, print_coverage, summarize
from .reports import predicted, validate_measurements
from .verification_report import export_report, summary_json


def add_command(sub):
    parser = sub.add_parser("verify", help="Check saved results and show endpoint coverage")
    parser.add_argument(
        "sources",
        metavar="SOURCE",
        nargs="+",
        type=Path,
        help="One or more assessment directories or ZIPs with distinct job and chain pairs",
    )
    parser.add_argument("--json", action="store_true", help="Write the summary to standard output")
    parser.add_argument(
        "-o", "--out", type=Path, help="Save HTML, SVG, TSV and JSON in a new directory"
    )
    parser.add_argument("--require-all", action="store_true", help="Return 3 for partial coverage")
    parser.set_defaults(func=verify)


class _HashedReader(io.RawIOBase):
    """Hash the exact uncompressed bytes consumed by the CSV reader."""

    def __init__(self, stream):
        self.stream = stream
        self.sha = hashlib.sha256()

    def readable(self):
        return True

    def readinto(self, buffer):
        count = self.stream.readinto(buffer)
        self.sha.update(memoryview(buffer)[:count])
        return count


def checked_table(report, name, checksum):
    with report.open(name) as raw:
        stream = _HashedReader(raw)
        with io.TextIOWrapper(io.BufferedReader(stream), encoding="utf-8-sig", newline="") as fp:
            yield from _read_rows(fp, name)
        require(stream.sha.hexdigest() == checksum, f"SHA-256 mismatch for {name}")


def _read_rows(fp, name):
    reader = csv.DictReader(fp, delimiter="\t", strict=True)
    header = reader.fieldnames or []
    require(
        header and all(k.strip() for k in header) and len(header) == len(set(header)),
        f"Invalid header in {name}",
    )
    if name == "biophysics.tsv":
        require(header == COLUMNS, "Invalid evidence header")
    for row in reader:
        require(None not in row and None not in row.values(), f"Ragged row in {name}")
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
    with open_report(directory) as report:
        result, _, _ = _check_results(report)
        return result


def _check_results(report):
    manifest = report.manifest()
    files = {"properties.tsv", "biophysics.tsv"}
    if manifest["structure"] is not None:
        files.add("residues.tsv")
    else:
        require("residues.tsv" not in report.members, "Unlisted residues.tsv in run directory")
    hashes = manifest["sha256"]
    require(isinstance(hashes, dict) and set(hashes) == files, "Unexpected manifest file set")

    def table(name):
        return checked_table(report, name, hashes[name])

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
    result = {"verified_files": sorted(files), "coverage": coverage, "failed_tools": failed}
    return result, manifest, ids


def check_collection(sources):
    """Combine counts only after verifying each source and its record identities."""
    seen = set()
    version = None
    summaries = []
    details = []
    failures = set()
    for index, source in enumerate(sources, 1):
        try:
            with open_report(source) as report:
                result, manifest, identities = _check_results(report)
            label = manifest.get("version")
            require(
                isinstance(label, str) and re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9.!_+-]*", label),
                "Missing or invalid ProtTimbre version",
            )
            require(version is None or label == version, "Mixed ProtTimbre versions")
            require(seen.isdisjoint(identities), "Duplicate job and chain across assessments")
        except (ValueError, KeyError, TypeError, OSError, csv.Error) as exc:
            raise ValueError(f"Source {index}: {exc}") from exc
        version = label
        seen.update(identities)
        coverage = result["coverage"]
        summaries.append(coverage)
        failures.update(result["failed_tools"])
        details.append(
            {
                "source": index,
                "status": "failed" if result["failed_tools"] else coverage_state(coverage),
                "rows": coverage["rows"],
                "complete_rows": coverage["complete_rows"],
                "predicted": coverage["predicted"],
                "possible": coverage["possible"],
                "measurements": manifest["measurement_rows"],
                "failed_tools": result["failed_tools"],
                "sha256": manifest["sha256"],
            }
        )
    require(details, "Provide at least one saved assessment")
    return {
        "version": version,
        "sources": details,
        "coverage": combine_coverage(summaries),
        "failed_tools": sorted(failures),
    }


def verify(args):
    if len(args.sources) == 1:
        result = check_results(args.sources[0])
    else:
        result = check_collection(args.sources)
    coverage = result["coverage"]
    if args.out:
        export_report(args.sources, args.out, result)
    if args.json:
        print(summary_json(result), end="")
    else:
        print("File checksums and evidence records agree.")
        if "sources" in result:
            print(
                f"Verified {len(result['sources'])} assessments from ProtTimbre {result['version']}."
            )
            for row in result["sources"]:
                print(
                    f"  Source {row['source']} · {row['status']} · {row['rows']} rows · "
                    f"{row['predicted']}/{row['possible']} predictions"
                )
        print_coverage(coverage)
        if args.out:
            print(f"Open {args.out / 'index.html'} to view the coverage report.")
    if result["failed_tools"]:
        return 2
    if args.require_all and coverage["complete_rows"] != coverage["rows"]:
        return 3
    return 0
