"""Publish aggregate coverage from an already verified assessment."""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .common import require
from .coverage_view import coverage_html, coverage_svg
from .reports import tsv

STATES = ("computed", "cached", "disabled", "failed")
COLUMNS = ("property", "rows", "predicted", "missing", "measurements", *STATES, "other")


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


def export_report(source, directory, result):
    """Stage all outputs together, leaving the source and existing destinations intact."""
    source, directory = Path(source), Path(directory)
    if source.is_dir():
        require(
            not directory.resolve().is_relative_to(source.resolve()),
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
