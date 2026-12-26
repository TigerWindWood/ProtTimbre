"""One comparison table, with one row per input protein."""

import sys
import tempfile
from copy import copy
from pathlib import Path, PureWindowsPath

from .common import AA, ENDPOINTS, SOLUBILITY_TOOLS, TOOLS, digest, require
from .engine import preview, solve
from .inputs import configure, contexts, inputs, solubility_config
from .reports import tsv

COLUMNS = (
    "job length solubility usability Tm_Lysate_C Tm_Cell_C Na4vSS nHS copies "
    "MW_Da pI charge_pH charge GRAVY KR_count DE_count Cys_count Tyr_count Trp_count "
    "epsilon280_reduced A280_1mg_mL_1cm protein_class host growth_c mode issues"
).split()


def composition(seq):
    if set(seq) - AA:
        return {}
    return {
        "KR_count": seq.count("K") + seq.count("R"),
        "DE_count": seq.count("D") + seq.count("E"),
        "Cys_count": seq.count("C"),
        "Tyr_count": seq.count("Y"),
        "Trp_count": seq.count("W"),
    }


def compact(group, seq, ph, extras):
    # Only the TPP request depends on mode. All other results are shared.
    first = group[0]
    row = {key: first.get(key) for key in COLUMNS}
    row.update({key: first.get(key) for key in extras})
    row.update(composition(seq))
    if "MW_Da" in first:
        row["charge_pH"] = ph
        # Beer-Lambert at 1 g/L, path length 1 cm, reduced cysteines.
        row["A280_1mg_mL_1cm"] = first["epsilon280_reduced"] / first["MW_Da"]
    if len(group) == 2:
        row["mode"] = "Both"
    issues = []
    for tool in (*TOOLS, *extras):
        split_modes = tool == "deepstabp" and len(group) > 1
        for rec in group if split_modes else [first]:
            status = rec.get(tool + "_status", "disabled")
            if status not in ("computed", "cached"):
                name = f"{tool}.{rec['mode']}" if split_modes else tool
                issues.append(f"{name}={status}")
    for rec in group:
        if "Tm_C" in rec:
            row[f"Tm_{rec['mode']}_C"] = rec["Tm_C"]
    row["issues"] = ",".join(issues)
    return row


def run_table(args):
    require(0 <= args.ph <= 14, "--ph must be between 0 and 14")
    require(args.batch_size > 0, "Use a positive batch size")
    require(not args.plddt or args.structure, "--plddt requires --structure")
    require(not args.out.exists() and not args.out.is_symlink(), "Use a new output file")
    if args.cache:
        paths = (
            args.fasta,
            args.structure,
            args.metadata,
            args.config,
            args.solubility_config,
            args.out,
        )
        require(
            args.cache.resolve() not in {p.resolve() for p in paths if p},
            "Cache path overlaps data",
        )
    batch = inputs(args)
    config = configure(args)
    extras = solubility_config(args.solubility_config)
    config.update(extras)
    annotations = {}
    distilled = config.get("netsolp", {}).get("model") == "Distilled"
    if args.structure:
        from .table_structure import FEATURES, SCORES, annotate, structure_inputs

        batch, annotations = structure_inputs(args, batch)
    metadata = contexts(batch, args, allow_both=True)
    sequences = {}
    groups = []
    for job, chain, seq in batch:
        meta = metadata[job, chain]
        for label in (job, meta["host"]):
            text = label.strip().replace("\\", "/")
            require(
                not PureWindowsPath(text).root and not text.startswith(("~/", "../", "./")),
                "Use labels without local paths",
            )
        sid = digest(seq)
        sequences[sid] = seq
        modes = ("Lysate", "Cell") if meta["mode"] == "Both" else (meta["mode"],)
        base = dict(job=job, length=len(seq), seq_sha256=sid, **meta)
        if annotations:
            base["sequence_source"] = annotations[job]["sequence_source"]
        groups.append([dict(base, mode=mode) for mode in modes])

    records = [record for group in groups for record in group]
    incomplete = False
    if annotations:
        ready = sum(a["structure_status"] == "ok" for a in annotations.values())
        incomplete = ready != len(groups) or not distilled
        if args.dry_run:
            print(f"Geometry precheck: {ready}/{len(groups)} complete chains")
            if not distilled:
                print("Paired scores require NetSolP Distilled.")
    if args.dry_run:
        status = preview(config, [g[0] for g in groups], sequences, args, thermal_records=records)
        return 3 if args.require_all and incomplete else status
    with tempfile.TemporaryDirectory() as work:
        # Keep logs and the default cache out of the result directory.
        settings = copy(args)
        settings.out = Path(work)
        stats = solve(config, records, sequences, settings)
    rows = [compact(g, sequences[g[0]["seq_sha256"]], args.ph, extras) for g in groups]
    columns = COLUMNS.copy()
    at = columns.index("usability")
    columns[at:at] = extras
    if annotations:
        for row in rows:
            annotate(row, annotations[row["job"]], distilled)
        paired = [SCORES["net_lr"], SCORES["net_3d"]]
        if set(extras) == set(SOLUBILITY_TOOLS):
            paired = list(SCORES.values())
        columns[1:1] = ["chain"]
        at = columns.index("solubility")
        columns[at:at] = paired
        structure = ["sequence_source", "structure_models", "structure_status"]
        if args.plddt:
            structure.append("mean_CA_pLDDT")
        columns[-1:-1] = [*structure, *FEATURES.values()]
        incomplete = incomplete or any(not set(paired) <= r.keys() for r in rows)
    content = tsv(rows, columns)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8", newline="") as output:
        output.write(content)
    print(f"{len(groups)} rows written to {args.out}")
    if any(s["failed"] for s in stats.values()):
        print("Some model batches failed. Check the issues column.", file=sys.stderr)
        return 2
    expected = {key for _, key, *_ in ENDPOINTS.values()} | set(extras)
    if args.require_all and (incomplete or any(not expected.issubset(r) for r in records)):
        print("Incomplete prediction coverage. Check the issues column.", file=sys.stderr)
        return 3
    return 0
