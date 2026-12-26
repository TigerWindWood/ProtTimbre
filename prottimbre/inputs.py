"""Read sequence identities independently of prediction settings."""

import csv
import os
import re

from .common import SOLUBILITY_TOOLS, TOOLS, read_json, require


def inputs(args):
    """Read FASTA records or defer sequence extraction to the structure reader."""
    if not args.fasta:
        require(args.structure, "Supply --structure or --fasta")
        return []
    require(not args.chain or args.structure, "--chain requires --structure")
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


def local_path(config, value, label):
    # Keep interpreter symlinks intact so virtual environments remain isolated.
    require(isinstance(value, str) and value.strip(), f"Missing path for {label}")
    val = os.path.expanduser(os.path.expandvars(value))
    if val.startswith(("./", "../")):
        val = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(config)), val))
    require(os.path.isabs(val), f"{label} must be absolute or start with ./ or ../")
    return val


def solubility_config(path):
    if not path:
        return {}
    raw = read_json(path)
    require(
        isinstance(raw, dict) and raw and set(raw) <= set(SOLUBILITY_TOOLS),
        "Expected a non-empty selection of solubility models",
    )
    selected = {}
    for name in SOLUBILITY_TOOLS:
        if name not in raw:
            continue
        c = raw[name]
        require(isinstance(c, dict), f"Invalid settings for {name}")
        if name == "wh_margin":
            require(not c, "WH takes no settings")
        elif name == "protein_sol":
            require(set(c) == {"archive"}, "Protein-Sol requires an archive")
            c["archive"] = local_path(path, c["archive"], "protein_sol.archive")
        else:
            require(
                set(c) == {"python", "assets", "backbone", "device", "version"},
                f"{name} requires python, assets, backbone, device and version",
            )
            require(c["device"] in ("cpu", "cuda"), f"Invalid {name} device")
            require(
                isinstance(c["version"], str) and re.fullmatch(r"[A-Za-z0-9_.-]+", c["version"]),
                f"Invalid {name} version",
            )
            for field in ("python", "assets", "backbone"):
                c[field] = local_path(path, c[field], f"{name}.{field}")
        selected[name] = c
    return selected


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
        if name == "stoic":
            model = c["model"]
            require(isinstance(model, str) and model.strip(), "Missing Stoic model")
            model = os.path.expanduser(os.path.expandvars(model))
            require(
                os.path.isabs(model) or re.fullmatch(r"[\w-][\w.-]*(/[\w-][\w.-]*)?", model),
                "Use an absolute Stoic model directory or a Hub model ID",
            )
            c["model"] = model
        for field in set(c) & {"python", "executable", "server", "models", "api_dir"}:
            c[field] = local_path(args.config, c[field], f"{name}.{field}")
    return {k: config[k] for k in TOOLS if k in config}


META = ("protein_class", "host", "growth_c", "mode", "target_copies", "group")
CLASSES = ("unspecified", "soluble", "membrane", "disordered", "peptide")


def contexts(items, args, *, allow_both=False):
    """Rows in a metadata file selectively override global command-line defaults."""
    by_id = {(job, chain): {f: getattr(args, f) for f in META} for job, chain, _ in items}
    if args.metadata:
        with args.metadata.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t", strict=True)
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
    modes = ("Cell", "Lysate", "Both", None) if allow_both else ("Cell", "Lysate", None)
    for m in by_id.values():
        require(m["protein_class"] in CLASSES, "Unknown protein class")
        require(m["mode"] in modes, "Invalid TPP mode")
        require(
            m["target_copies"] is None or m["target_copies"] > 0, "target_copies must be positive"
        )
        for k in ("group", "host"):
            value = m[k]
            require(not value or (value.isprintable() and value[0] not in "=+-@"), f"Invalid {k}")
    return by_id
