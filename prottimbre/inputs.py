"""Read sequence identities independently of prediction settings."""

import csv
import os
import re

from .common import TOOLS, canonical, digest, read_json, require


def inputs(args):
    """Keep the upstream job identity even if multiple jobs share the same chain."""
    items = []
    if args.run:
        plan = read_json(args.run / "plan.json")
        stamp = plan.pop("plan_id")
        require(stamp == digest(canonical(plan)), "DesignChord plan hash mismatch")
        for key, job in plan["jobs"].items():
            require(key == job["job"], "Inconsistent job ID")
            for chain, seq in job["proteins"].items():
                if not args.chain or chain == args.chain:
                    items.append((key, chain, seq))
        if args.chain:
            require(
                len(items) == len(plan["jobs"]), "Selected chain is missing from at least one job"
            )
    elif args.fasta:
        require(not args.chain or args.structure, "--chain requires --run or --structure")
        seqs = {}
        name = None
        for raw in args.fasta.read_text(encoding="utf-8-sig").splitlines():
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                parts = line[1:].split()
                require(parts, "Missing FASTA ID")
                name = parts[0]
                require(name not in seqs, f"Duplicate FASTA ID: {name}")
                seqs[name] = []
            else:
                require(name is not None, "Sequence before first header")
                seqs[name].append("".join(line.split()).upper())
        items = [(job, "A", "".join(parts)) for job, parts in seqs.items()]
    elif not args.structure:
        raise ValueError("Supply --structure, --fasta or --run")
    if args.run or args.fasta:
        require(items, "No input records")
    validate_items(items)
    return items


def validate_items(items):
    for job, chain, seq in items:
        require(
            job and job.isprintable() and not job.startswith(("=", "+", "-", "@")),
            "Unsafe or empty job ID",
        )
        require(re.fullmatch("[A-Za-z0-9_.]+", chain), "Invalid chain")
        require(
            seq and seq.isascii() and seq.isalpha() and seq.isupper(),
            f"{job}: invalid protein sequence",
        )


def configure(args):
    config = read_json(args.config) if args.config else {}
    require(
        isinstance(config, dict) and not set(config).difference(TOOLS),
        "Unexpected backend in config",
    )
    config.setdefault("descriptors", {})
    require(config["descriptors"] == {}, "Use --ph to set charge conditions")
    config["descriptors"] = {"version": "biopython-1.87", "ph": args.ph}
    config.setdefault("aggrescan", {})
    require(config["aggrescan"] == {}, "AGGRESCAN has no user parameters")
    config["aggrescan"] = {"version": "protpy-1.6.0-psico"}
    if args.only:
        require(set(args.only) <= set(config), "Selected tool missing from config")
        config = {name: config[name] for name in TOOLS if name in args.only}
    for name, c in config.items():
        require(isinstance(c, dict), f"Invalid settings for {name}")
        tag = c.get("version")
        require(
            isinstance(tag, str) and re.fullmatch(r"[A-Za-z0-9_.-]+", tag),
            f"{name} needs a version identifier",
        )
        if name == "netsolp":
            require(
                c.get("model") in ("Distilled", "ESM1b", "ESM12", "Both"),
                "Unsupported NetSolP model",
            )
            require(
                type(c.get("threads", 4)) is int and c.get("threads", 4) > 0, "Invalid thread count"
            )
            keys = {"version", "python", "server", "models", "model", "threads"}
            required = keys - {"threads"}
        elif name == "deepstabp":
            keys = required = {"version", "python", "api_dir"}
        elif name == "stoic":
            require(c.get("device", "auto") in ("auto", "cuda", "cpu"), "Unsupported Stoic device")
            keys = {"version", "executable", "model", "device"}
            required = keys - {"device"}
        else:
            continue
        require(required <= set(c) <= keys, f"{name}: check config keys. Expected {sorted(keys)}")
        for field in set(c) & {"python", "executable", "server", "models", "api_dir"}:
            # Do not resolve python symlinks; venv paths must stay intact.
            val = os.path.expanduser(os.path.expandvars(c[field]))
            require(os.path.isabs(val), f"{name}.{field} must be an absolute path")
            c[field] = val
    return {k: config[k] for k in TOOLS if k in config}


META = ("protein_class", "host", "growth_c", "mode", "target_copies", "group")
CLASSES = ("unspecified", "soluble", "membrane", "disordered", "peptide")


def contexts(items, args):
    """Rows in a metadata file selectively override global command-line defaults."""
    by_id = {(job, chain): {f: getattr(args, f) for f in META} for job, chain, _ in items}
    if args.metadata:
        with args.metadata.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            keys = reader.fieldnames or []
            require(
                len(keys) == len(set(keys))
                and {"job", "chain"} <= set(keys) <= set(META) | {"job", "chain"},
                "Bad metadata header",
            )
            seen = set()
            for row in reader:
                require(None not in row and None not in row.values(), "Ragged metadata row")
                tag = (row["job"], row["chain"])
                require(
                    tag in by_id and tag not in seen, f"Unknown or duplicate metadata row {tag}"
                )
                seen.add(tag)
                for k in META:
                    v = row.get(k, "").strip()
                    if v:
                        by_id[tag][k] = int(v) if k in ("growth_c", "target_copies") else v
    for m in by_id.values():
        require(m["protein_class"] in CLASSES, "Unknown protein class")
        require(m["mode"] in ("Cell", "Lysate", None), "Invalid TPP mode")
        require(
            m["target_copies"] is None or m["target_copies"] > 0, "target_copies must be positive"
        )
        for k in ("group", "host"):
            value = m[k]
            require(not value or (value.isprintable() and value[0] not in "=+-@"), f"Invalid {k}")
    return by_id
