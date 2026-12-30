"""Write per-chain results, predictions and measurements, and the run manifest."""

import csv
import io
import json
import os
import tempfile
from collections import defaultdict
from pathlib import Path

from .adapters import num
from .common import COLUMNS, ENDPOINTS, FIELDS, TOOLS, VERSION, digest, require
from .coverage import summarize
from .engine import public_settings
from .inputs import META


def atomic_text(path, content):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix=".writing-")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as f:
            f.write(content)
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def tsv(rows, columns):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def measurements(path, allowed):
    if not path:
        return []
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", strict=True)
        require(sorted(reader.fieldnames or []) == sorted(COLUMNS), "Wrong measurement header")
        return validate_measurements(reader, allowed)


def validate_measurements(rows, allowed):
    """Validate measured evidence on import and when reading archived results."""
    result = []
    seen = set()
    for row in rows:
        require(None not in row and None not in row.values(), "Ragged measurement row")
        row = {k: v.strip() for k, v in row.items()}
        require(row["evidence"] == "measured", "Only measurements accepted in --measurements")
        require(
            row["job"] in allowed and row["property"] in ENDPOINTS,
            "Unknown measurement ID or property",
        )
        for k, v in row.items():
            require(v and v.isprintable(), "Incomplete measurement")
            if k in ("unit", "value", "source", "context"):
                require(
                    v.lower() not in {"na", "n/a", "nan", "none", "null", "unknown", "-", "—"},
                    "Missing measurement",
                )
            if k != "value" or row["unit"] == "category":
                require(v[0] not in "=+-@", "Invalid text field")
        if row["unit"] != "category":
            num(row["value"])
        tag = tuple(row[k] for k in ("job", "property", "source", "context", "replicate"))
        require(tag not in seen, "Duplicate measurement")
        seen.add(tag)
        result.append(row)
    return result


def predicted(r, config):
    for prop, (name, key, unit, context) in ENDPOINTS.items():
        if key not in r:
            continue
        info = config[name]
        src = f"{name} {info['version']}"
        if name == "netsolp":
            src += " " + info["model"]
        if name == "deepstabp":
            context += f", {r['mode']}, source growth {r['growth_c']} degC"
        context = f"chain {r['chain']}, {context}, class {r['protein_class']}"
        val = r[key]
        if prop == "oligomeric_state":
            val = f"{val}-mer"
        yield dict(
            job=r["job"],
            property=prop,
            evidence="predicted",
            value=val,
            unit=unit,
            context=context,
            source=src,
            replicate="1",
        )


def front(points):
    """Nondominated triples, all minimized. Equal scores stay together. O(n log n)."""
    ys = {y: i + 1 for i, y in enumerate(sorted({b for a, b, c in points}))}
    tree = [float("inf")] * (len(ys) + 1)
    keep = set()
    for point in sorted(set(points)):
        x, y, z = point
        pos = i = ys[y]
        best = float("inf")
        while i:
            best = min(best, tree[i])
            i -= i & -i
        if best > z:
            keep.add(point)
            while pos < len(tree):
                tree[pos] = min(tree[pos], z)
                pos += pos & -pos
    return keep


def compare(records, axis="Na4vSS"):
    """Compare proteins within each group. Do not double count NetSolP S and U."""
    pools = defaultdict(list)
    for row in records:
        state = row.get("copies")
        target = row["target_copies"]
        row["target_match"] = "" if not state or not target else int(state == target)
        if row["target_match"] == 0:
            row["pareto"] = "review_state"
        elif (
            not row["group"]
            or row["protein_class"] != "soluble"
            or row["host"] != "ecoli"
            or not target
        ):
            row["pareto"] = "out_of_scope"
        elif axis != "Na4vSS" and (
            row.get("structure_status") != "ok" or row.get("assembly_status", "ok") != "ok"
        ):
            row["pareto"] = "review_structure"
        elif not all(k in row for k in ("copies", "usability", axis, "Tm_C")):
            row["pareto"] = "incomplete"
        else:
            cohort = tuple(row[k] for k in META)
            pools[cohort].append((row, (-row["usability"], row[axis], -row["Tm_C"])))
    for members in pools.values():
        points = front([p for r, p in members])
        single = len({r["seq_sha256"] for r, p in members}) < 2
        for r, p in members:
            r["pareto"] = "no_comparator" if single else ("front" if p in points else "dominated")


def report(records, stats, config, args, measured, residues, structure_stats):
    if args.pareto:
        compare(records, args.aggregation_axis)
    else:
        for row in records:
            if row.get("copies") and row["target_copies"]:
                row["target_match"] = int(row["copies"] == row["target_copies"])
    columns = ["job", "chain", "length", "seq_sha256", *META, "charge_pH", "scope_note"]
    if args.structure:
        from .structure import CHAIN_FIELDS, RESIDUE_FIELDS

        columns += CHAIN_FIELDS
    for name in TOOLS:
        columns += FIELDS[name]
    columns += ["target_match", "pareto", "n_predicted"] + [t + "_status" for t in TOOLS]
    observations = []
    for r in records:
        obs = list(predicted(r, config))
        observations.extend(obs)
        r["n_predicted"] = len(obs)
        for name in TOOLS:
            r.setdefault(name + "_status", "disabled")
    outputs = {
        "properties.tsv": tsv(records, columns),
        "biophysics.tsv": tsv(observations + measured, COLUMNS),
    }
    if args.structure:
        outputs["residues.tsv"] = tsv(residues, RESIDUE_FIELDS)
    coverage = summarize(records, measured)
    summary = {
        "structure": structure_stats or None,
        "aggregation_axis": args.aggregation_axis if args.pareto else None,
        "version": VERSION,
        "input_type": "paired"
        if args.fasta and args.structure
        else ("fasta" if args.fasta else "structure"),
        "rows": len(records),
        "unique_sequences": len({r["seq_sha256"] for r in records}),
        "models": {n: public_settings(c) for n, c in config.items()},
        "stats": stats,
        "predictions_per_property": {
            prop: data["predicted"] for prop, data in coverage["by_property"].items()
        },
        "coverage": coverage,
        "measurement_rows": len(measured),
        "comparison": bool(args.pareto),
        "sha256": {n: digest(s) for n, s in outputs.items()},
    }
    for filename, content in outputs.items():
        atomic_text(args.out / filename, content)
    atomic_text(args.out / "manifest.json", json.dumps(summary, indent=2, allow_nan=False) + "\n")
    return summary
