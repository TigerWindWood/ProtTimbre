"""Cache and run independent prediction tasks by their actual inputs."""

import csv
import json
import sqlite3
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

from .adapters import ADAPTERS, aggregate, descriptors, validate
from .common import AA, ENDPOINTS, SOLUBILITY_TOOLS, TOOLS, VERSION, canonical, digest


def eligibility(name, seq, meta):
    if meta.get("sequence_source") in ("coordinate_break", "nonstandard_polymer"):
        return "unverified_construct"
    if set(seq) - AA:
        return "noncanonical"
    if name == "descriptors":
        return ""
    if name == "aggrescan":
        return "length_lt_5" if len(seq) < 5 else ""
    if name == "protein_sol" and len(seq) < 21:
        return "length_lt_21"
    if name == "plm_sol" and len(seq) < 9:
        return "length_lt_9"
    if name in ("netsolp", "plm_sol", "oracle_sol", "wh_margin"):
        if meta["host"] != "ecoli":
            return "needs_ecoli_host"
        if meta["protein_class"] in ("membrane", "peptide", "disordered"):
            return "outside_expression_scope"
    if name == "deepstabp" and (meta["growth_c"] is None or not meta["mode"]):
        return "needs_growth_c_and_mode"
    if name in ("stoic", "netsolp", "oracle_sol", "plm_sol") and len(seq) > 1022:
        return "length_gt_1022"
    return ""


def settings(name, base, m):
    if name == "deepstabp":
        return dict(base, growth_c=m["growth_c"], mode=m["mode"])
    return base


def public_settings(config):
    # Version labels identify the user's model snapshots. Do not publish local paths.
    return {
        k: v
        for k, v in config.items()
        if k in {"version", "ph", "mode", "growth_c", "device", "threads"}
        or k == "model"
        and v in ("ESM1b", "Distilled", "ESM12", "Both")
    }


def invoke(name, c, batch, out):
    if name == "descriptors":
        return list(descriptors(batch, c["ph"]))
    if name == "aggrescan":
        return list(aggregate(batch))
    if name in ("wh_margin", "protein_sol"):
        from .solubility_classic import protein_sol, wh_margin

        if name == "wh_margin":
            return [(key, {name: wh_margin(seq)}) for key, seq in batch.items()]
        scores = protein_sol(batch, Path(c["archive"]))
        return [(key, {name: score}) for key, score in scores.items()]
    with tempfile.TemporaryDirectory(prefix=f".{name}-", dir=out) as work:
        return list(ADAPTERS[name](batch, c, Path(work), out / (name + ".log")))


def group_requests(name, base, records, sequences):
    """Group eligible rows by settings and sequence for both preview and execution."""
    pending = defaultdict(dict)
    mapped = defaultdict(list)
    skipped = Counter()
    for r in records:
        sid = r["seq_sha256"]
        reason = eligibility(name, sequences[sid], r)
        if reason:
            r[name + "_status"] = reason
            skipped[reason] += 1
            continue
        c = settings(name, base, r)
        signature = canonical(c)
        mapped[signature, sid].append(r)
        pending[signature][sid] = sequences[sid]
    return pending, mapped, skipped


def preview(config, records, sequences, args, *, thermal_records=None):
    """Describe eligibility and the work required with an empty cache."""
    print(f"Dry run. Records={len(records)}, unique sequences={len(sequences)}. Cache ignored.")
    if thermal_records is None:
        thermal_records = records
    eligible = 0
    extras = [name for name in SOLUBILITY_TOOLS if name in config]
    for name in (*TOOLS, *extras):
        if name not in config:
            print(f"{name}: disabled")
            continue
        rows = thermal_records if name == "deepstabp" else records
        pending, _, skipped = group_requests(name, config[name], rows, sequences)
        n = len(rows) - sum(skipped.values())
        eligible += (
            n if name in extras else n * sum(tool == name for tool, *_ in ENDPOINTS.values())
        )
        unique = sum(map(len, pending.values()))
        batches = sum((len(g) + args.batch_size - 1) // args.batch_size for g in pending.values())
        reasons = "".join(f", {reason}={count}" for reason, count in sorted(skipped.items()))
        print(f"{name}: {n}/{len(rows)} eligible, requests={unique}, batches={batches}{reasons}")
    total = len(records) * (len(ENDPOINTS) - 1 + len(extras)) + len(thermal_records)
    print(f"Eligible endpoints {eligible}/{total}. No models or installation checks were run.")
    return 3 if args.require_all and eligible != total else 0


def solve_tool(name, base, records, sequences, db, args):
    pending, mapped, skipped = group_requests(name, base, records, sequences)
    stats = {
        "unique_requested": 0,
        "computed": 0,
        "cache_hits": 0,
        "failed": 0,
        "skipped_rows": sum(skipped.values()),
    }
    status = name + "_status"
    for signature, group in pending.items():
        c = json.loads(signature)
        identity = digest(canonical([VERSION, name, c]))
        keys = list(group)
        stats["unique_requested"] += len(keys)
        fresh = []

        def apply(sid, rec, origin):
            for r in mapped[signature, sid]:
                r.update(rec)
                r[status] = origin

        for key in keys:
            old = (
                None
                if args.refresh
                else db.execute(
                    "SELECT result FROM scores WHERE model=? AND seq=?", (identity, key)
                ).fetchone()
            )
            if old:
                apply(key, validate(name, json.loads(old[0])), "cached")
                stats["cache_hits"] += 1
            else:
                fresh.append(key)
        for start in range(0, len(fresh), args.batch_size):
            batch = {key: group[key] for key in fresh[start : start + args.batch_size]}
            if args.refresh:
                # Commit before inference so even a failed refresh cannot revive stale values.
                with db:
                    db.executemany(
                        "DELETE FROM scores WHERE model=? AND seq=?",
                        [(identity, key) for key in batch],
                    )
            if name in ADAPTERS:
                context = f" ({c['mode']}, {c['growth_c']} degC)" if name == "deepstabp" else ""
                print(
                    f"{name}{context}: running requests {start + 1}-{start + len(batch)} "
                    f"of {len(fresh)} for this condition",
                    flush=True,
                )
            try:
                pairs = invoke(name, c, batch, args.out)
                if len(pairs) != len(batch) or {k for k, _ in pairs} != set(batch):
                    raise ValueError("Missing, duplicate or unknown result IDs")
                checked = {k: validate(name, rec) for k, rec in pairs}
            except (
                csv.Error,
                ValueError,
                TypeError,
                KeyError,
                ImportError,
                OSError,
                subprocess.CalledProcessError,
            ) as e:
                msg = f"{name} batch {1 + start // args.batch_size}: {type(e).__name__} {e}"
                print(msg, file=sys.stderr)
                with (args.out / (name + ".log")).open("a", encoding="utf8") as log:
                    print(msg, file=log)
                for key in batch:
                    apply(key, {}, "failed")
                stats["failed"] += len(batch)
                continue
            with db:
                db.executemany(
                    "INSERT OR REPLACE INTO scores VALUES(?,?,?)",
                    [(identity, k, canonical(v)) for k, v in checked.items()],
                )
            for key, rec in checked.items():
                apply(key, rec, "computed")
            stats["computed"] += len(batch)
    return stats


def solve(config, records, sequences, args):
    path = args.cache or args.out / "cache.sqlite"
    path.parent.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(path, timeout=60)
    try:
        db.execute(
            "CREATE TABLE IF NOT EXISTS scores (model TEXT,seq TEXT,result TEXT,PRIMARY KEY(model,seq))"
        )
        stats = {}
        for name, c in config.items():
            started = time.monotonic()
            stats[name] = solve_tool(name, c, records, sequences, db, args)
            stats[name]["elapsed_seconds"] = round(time.monotonic() - started, 3)
            print(name, stats[name], flush=True)
        return stats
    finally:
        db.close()
