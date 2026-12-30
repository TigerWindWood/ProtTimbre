"""Publish aggregate coverage from verified assessments."""

import hashlib
import json
from os import PathLike
from pathlib import Path
from tempfile import TemporaryDirectory

from .common import require
from .coverage_view import coverage_html, coverage_svg
from .reports import tsv

STATES = ("computed", "cached", "disabled", "failed")
COLUMNS = ("property", "rows", "predicted", "missing", "measurements", *STATES, "other")
SOURCE_COLUMNS = (
    "source",
    "version",
    "status",
    "rows",
    "complete_rows",
    "predicted",
    "possible",
    "measurements",
    "failed_tools",
    "properties_sha256",
    "biophysics_sha256",
    "residues_sha256",
)


def coverage_rows(coverage):
    """Keep measurements separate from the per-row prediction denominator."""
    total = coverage["rows"]
    for prop, item in coverage["by_property"].items():
        statuses = item["statuses"]
        counts = {name: statuses.get(name, 0) for name in STATES}
        yield {
            "property": prop,
            "rows": total,
            "predicted": item["predicted"],
            "missing": total - item["predicted"],
            "measurements": item["measurements"],
            **counts,
            "other": sum(n for name, n in statuses.items() if name not in STATES),
        }


def summary_json(result):
    return json.dumps(result, indent=2, allow_nan=False) + "\n"


def source_rows(result):
    """Identify input tables by checksum without publishing paths or job IDs."""
    for source in result["sources"]:
        row = dict(source)
        hashes = row.pop("sha256")
        row["version"] = result["version"]
        row["failed_tools"] = ",".join(row["failed_tools"])
        for name, checksum in hashes.items():
            row[Path(name).stem + "_sha256"] = checksum
        yield row


def export_report(source, directory, result):
    """Stage all outputs together, leaving the source and existing destinations intact."""
    sources = [source] if isinstance(source, (str, PathLike)) else source
    directory = Path(directory)
    target = directory.resolve()
    for path in map(Path, sources):
        if path.is_dir():
            require(
                not target.is_relative_to(path.resolve()),
                "Choose a report destination outside the assessment directory",
            )
    require(not directory.exists() and not directory.is_symlink(), "Report destination exists")
    rows = list(coverage_rows(result["coverage"]))
    svg = coverage_svg(result["coverage"], rows)
    files = {
        "summary.json": summary_json(result),
        "coverage.tsv": tsv(rows, COLUMNS),
        "coverage.svg": svg,
        "index.html": coverage_html(result, rows, svg),
    }
    if "sources" in result:
        files["sources.tsv"] = tsv(source_rows(result), SOURCE_COLUMNS)
    directory.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=directory.parent, prefix=".prottimbre-") as work:
        staged = Path(work) / "report"
        staged.mkdir()
        checksums = []
        for name, text in sorted(files.items()):
            data = text.encode("utf-8")
            (staged / name).write_bytes(data)
            checksums.append(f"{hashlib.sha256(data).hexdigest()}  {name}\n")
        (staged / "SHA256SUMS").write_bytes("".join(checksums).encode("ascii"))
        require(not directory.exists() and not directory.is_symlink(), "Report destination exists")
        staged.rename(directory)
