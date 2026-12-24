"""ProtTimbre command line."""

import argparse
import csv
import sqlite3
import sys
from pathlib import Path

from . import __version__
from .common import AA, TOOLS, digest, require
from .coverage import print_coverage
from .engine import solve
from .inputs import CLASSES, configure, contexts, inputs, validate_items
from .reports import measurements, report


def assess(args):
    require(0 <= args.ph <= 14, "--ph must be between 0 and 14")
    require(args.batch_size > 0, "Use a positive batch size")
    args.out = args.out.resolve()
    require(20 <= args.sasa_points <= 5000, "Use 20 to 5000 sphere points")
    require(not args.plddt or args.structure, "--plddt requires --structure")
    require(
        args.aggregation_axis == "Na4vSS" or args.structure and args.pareto,
        "The structural axis requires --structure and --pareto",
    )
    if args.run:
        forbidden = [args.run.resolve() / x for x in ("report", "inputs", "af3")]
        require(
            not any(args.out.is_relative_to(d) for d in forbidden),
            "Use a separate properties directory",
        )
    for source in (args.measurements, args.fasta, args.metadata, args.config, args.structure):
        if source:
            require(
                source.resolve()
                not in {
                    args.out / n
                    for n in (
                        "properties.tsv",
                        "biophysics.tsv",
                        "manifest.json",
                        "cache.sqlite",
                        "residues.tsv",
                    )
                },
                "Input and output paths overlap",
            )
    batch = inputs(args)
    config = configure(args)
    surface, residues, structure_stats = {}, {}, {}
    if args.structure:
        from .structure import collect_structures

        batch, surface, residues, structure_stats = collect_structures(args, batch)
        validate_items(batch)
    meta = contexts(batch, args)
    measured = measurements(args.measurements, {job for job, chain, seq in batch})
    sequences = {}
    records = []
    for job, chain, seq in batch:
        sid = digest(seq)
        sequences[sid] = seq
        m = meta[job, chain]
        notes = []
        if set(seq) - AA:
            notes.append("noncanonical_sequence")
        if m["protein_class"] == "membrane":
            notes.append("hydrophobic_spans_can_inflate_aggregation")
        if m["protein_class"] in ("peptide", "disordered"):
            notes.append("interpret_Tm_and_state_with_caution")
        if m["protein_class"] == "unspecified":
            notes.append("class_unverified")
        if args.run:
            notes.append("individual_chain")
        records.append(
            dict(
                job=job,
                chain=chain,
                length=len(seq),
                seq_sha256=sid,
                **m,
                **surface.get((job, chain), {}),
                charge_pH=args.ph if "descriptors" in config else None,
                scope_note=",".join(notes),
            )
        )
    args.out.mkdir(exist_ok=True, parents=True)
    stats = solve(config, records, sequences, args)
    summary = report(records, stats, config, args, measured, residues, structure_stats)
    print(f"{len(records)} records, {len(sequences)} unique sequences. Results in {args.out}")
    print_coverage(summary["coverage"])
    if any(t["failed"] for t in stats.values()):
        print("Some model batches failed. Inspect the status columns and logs.", file=sys.stderr)
        return 2
    if args.require_all and summary["coverage"]["complete_rows"] != len(records):
        print("Incomplete five-property coverage.", file=sys.stderr)
        return 3
    return 0


def build_parser():
    p = argparse.ArgumentParser(
        prog="prottimbre",
        description="Assess protein sequences and benchmark property predictions.",
    )
    p.add_argument("--version", action="version", version="%(prog)s " + __version__)
    sub = p.add_subparsers(required=True)
    a = sub.add_parser("assess", help="Calculate sequence properties and run configured models")
    a.add_argument(
        "--structure",
        "--structures",
        type=Path,
        help="PDB/mmCIF file or directory, optionally checked against FASTA or a run",
    )
    a.add_argument("--plddt", action="store_true", help="Interpret CA B values as predicted pLDDT")
    a.add_argument(
        "--sasa-points", type=int, default=100, help="Shrake-Rupley sampling points per atom"
    )
    a.add_argument(
        "--aggregation-axis",
        choices=["Na4vSS", "hotspot_sc_fraction"],
        default="Na4vSS",
        help="Lower-is-better axis in the Pareto comparison",
    )
    choice = a.add_mutually_exclusive_group()
    choice.add_argument("--fasta", type=Path, help="Each FASTA record is an independent protein")
    choice.add_argument("--run", type=Path, help="DesignChord directory containing plan.json")
    a.add_argument("-o", "--out", type=Path, required=True)
    a.add_argument("--chain", help="Select an author chain ID present in all structures or jobs")
    a.add_argument("--config", type=Path, help="JSON with local model locations")
    a.add_argument("--only", nargs="+", choices=TOOLS, help="Run a subset of configured tools")
    a.add_argument("--ph", type=float, default=7.0, help="Charge calculation only (default 7)")
    a.add_argument("--protein-class", choices=CLASSES, default="unspecified")
    a.add_argument(
        "--host", default="unspecified", help="Use ecoli to enable configured NetSolP predictions"
    )
    a.add_argument("--growth-c", type=int, help="Source organism growth temperature (degrees C)")
    a.add_argument("--mode", choices=["Cell", "Lysate"], help="TPP reference context")
    a.add_argument("--target-copies", type=int, help="Desired copy number of isolated protein")
    a.add_argument("--group", help="Label only a comparable set of proteins")
    a.add_argument("--metadata", type=Path, help="TSV overrides by job and chain")
    a.add_argument(
        "--measurements", type=Path, help="Append existing experimental records to the long table"
    )
    a.add_argument(
        "--pareto",
        action="store_true",
        help="Identify nondominated soluble E. coli candidates per group",
    )
    a.add_argument("--cache", type=Path, help="Reuse this SQLite file across runs")
    a.add_argument("--refresh", action="store_true", help="Recalculate cached predictions")
    a.add_argument(
        "--batch-size", type=int, default=512, help="Distinct inputs per model invocation"
    )
    a.add_argument(
        "--require-all",
        action="store_true",
        help="Return status 3 on incomplete five-property coverage",
    )
    a.set_defaults(func=assess)
    from .benchmark import add_command
    from .doctor import add_command as add_doctor
    from .verify import add_command as add_verify

    add_doctor(sub)
    add_verify(sub)

    add_command(sub)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, KeyError, TypeError, OSError, sqlite3.Error, csv.Error, ImportError) as e:
        print(f"prottimbre: {e}", file=sys.stderr)
        return 1
