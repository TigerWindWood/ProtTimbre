"""Map whole protein sequences to coordinates and quantify exposure in two contexts."""

import gzip
import hashlib
import json
import re
import sqlite3

import gemmi
import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.SASA import ShrakeRupley

from .common import AA, VERSION, canonical, digest, require

SUFFIX = re.compile(r"\.(?:pdb|cif|mmcif)(?:\.gz)?$", re.I)
BACKBONE = {"N", "CA", "C", "O", "OXT"}
HYDROPHOBIC = set("AVILMFWY")
HEAVY = dict(
    zip("ACDEFGHIKLMNPQRSTVWY", (5, 6, 8, 9, 11, 4, 10, 8, 9, 8, 8, 8, 7, 9, 11, 6, 7, 7, 14, 12))
)
# Conchillo-Sole et al. 2007, supplementary table 1. Use the same terminal
# convention and length-dependent window as protpy 1.6.0, window="psico".
A3V = dict(
    zip(
        "ACDEFGHIKLMNPQRSTVWY",
        (
            -0.036,
            0.604,
            -1.836,
            -1.412,
            1.754,
            -0.535,
            -1.033,
            1.822,
            -0.931,
            1.380,
            0.910,
            -1.302,
            -0.334,
            -1.231,
            -1.240,
            -0.294,
            -0.159,
            1.594,
            1.037,
            1.159,
        ),
    )
)
STRUCTURE_SCORES = (
    "mean_CA_pLDDT sasa_isolated_A2 sasa_assembly_A2 buried_by_partners_A2 "
    "hydrophobic_sc_isolated_A2 hydrophobic_sc_assembly_A2 hotspot_sc_isolated_A2 "
    "hotspot_sc_assembly_A2 hotspot_sc_fraction"
).split()
CHAIN_FIELDS = (
    "structure_sha256 sequence_source structure_status assembly_status structure_models "
    "protein_chains observed_residues coordinate_coverage incomplete_residues"
).split() + STRUCTURE_SCORES
RESIDUE_FIELDS = "job chain seq_position residue auth_residue hotspot CA_pLDDT sasa_isolated_A2 sasa_assembly_A2 sc_isolated_A2 sc_assembly_A2 buried_by_partners_A2".split()


def hotspot_mask(seq):
    n = len(seq)
    if n < 5 or set(seq) - AA:
        return None
    width = 5 + 2 * sum(n > limit for limit in (75, 175, 300))
    vals = np.array([A3V[x] for x in seq])
    means = np.lib.stride_tricks.sliding_window_view(vals, width).mean(axis=1)
    above = np.pad(means, width // 2, mode="edge") > -0.02
    mask = [False] * n
    start = 0
    for i, aa in enumerate(seq + "P"):
        if aa == "P" or not above[i]:
            if i - start >= 5:
                mask[start:i] = [True] * (i - start)
            start = i + 1
    return mask


def coord_paths(path):
    if path.is_file():
        require(SUFFIX.search(path.name), "Expected a PDB or mmCIF file")
        paths = [path]
    else:
        require(path.is_dir(), "Structure input was not found")
        paths = sorted(p for p in path.iterdir() if p.is_file() and SUFFIX.search(p.name))
        if not paths:
            paths = sorted(
                p for p in path.glob("*/*_model.cif") if p.stem == p.parent.name + "_model"
            )
    require(paths, "No structure files found")
    result = {}
    for f in paths:
        key = SUFFIX.sub("", f.name)
        if f.parent != path and path.is_dir() and key == f.parent.name + "_model":
            key = f.parent.name
        require(key and key not in result, f"Ambiguous structure stem {key}")
        result[key] = f
    return result


def checksum(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    h = hashlib.sha256()
    with opener(path, "rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def residue_info(raw):
    """Select one conformer per residue. Keep shared atoms and ignore hydrogens."""
    atoms = [a for a in raw if not a.is_hydrogen() and a.occ > 0]
    if not atoms:
        return {}
    occ = {}
    for a in atoms:
        if a.altloc != "\x00":
            occ[a.altloc] = occ.get(a.altloc, 0) + a.occ
    best = min(occ, key=lambda k: (-occ[k], k)) if occ else ""
    chosen = {}
    for a in atoms:
        if a.altloc not in ("\x00", best):
            continue
        if a.name not in chosen or a.occ > chosen[a.name].occ:
            chosen[a.name] = a
    return chosen


def parse(path):
    try:
        s = gemmi.read_structure(str(path))
    except RuntimeError as error:
        raise ValueError(f"Cannot read structure {path.name}: {error}") from error
    require(len(s) > 0, f"No models in {path.name}")
    s.setup_entities()
    s.assign_label_seq_id()
    model = Model(0)
    chains = {}
    for c in s[0]:
        entity = s.get_entity_of(c.get_polymer()) if len(c.get_polymer()) else None
        declared = (
            gemmi.one_letter_code(entity.full_sequence).upper()
            if entity and entity.full_sequence
            else ""
        )
        name = c.name.strip() or "_"
        chain = Chain(name)
        records = []
        for raw in c:
            info = gemmi.find_tabulated_residue(raw.name)
            if not info.is_amino_acid() or raw.entity_type != gemmi.EntityType.Polymer:
                continue
            atoms = residue_info(raw)
            if not atoms:
                continue
            aa = info.one_letter_code.upper()
            if aa not in AA or not info.is_standard():
                aa = "X"
            bio = Residue((" ", len(records) + 1, " "), raw.name, " ")
            for atom in atoms.values():
                xyz = np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=np.float64)
                require(np.isfinite(xyz).all(), "Nonfinite atom coordinates")
                bio.add(
                    Atom(
                        atom.name,
                        xyz,
                        float(atom.b_iso),
                        float(atom.occ),
                        " ",
                        atom.name,
                        atom.serial,
                        element=atom.element.name.upper(),
                    )
                )
            chain.add(bio)
            records.append((raw.label_seq, aa, str(raw.seqid), bio))
        if not records:
            continue
        require(name not in chains, f"Duplicate protein chain {name}")
        model.add(chain)
        observed = "".join(r[1] for r in records)
        if declared:
            seq = declared
            indices = [r[0] for r in records]
            if observed == seq:
                indices = list(range(1, len(seq) + 1))
            elif s.input_format == gemmi.CoorFormat.Pdb and all(r[2].isdigit() for r in records):
                # PDB has no label_seq_id. With repeats, alignment alone can put a
                # gap at the wrong terminus. Prefer a fully consistent author index.
                auth = [int(r[2]) for r in records]
                if auth == sorted(set(auth)) and all(
                    1 <= i <= len(seq) and seq[i - 1] == r[1] for i, r in zip(auth, records)
                ):
                    indices = auth
            valid = all(
                i and 1 <= i <= len(seq) and (seq[i - 1] == r[1] or r[1] == "X")
                for i, r in zip(indices, records)
            )
            require(
                valid and indices == sorted(set(indices)),
                f"{path.name} chain {name}: declared sequence conflicts with coordinates",
            )
            source = "declared"
        else:
            seq = observed
            indices = list(range(1, len(seq) + 1))
            source = "coordinates_only"
        if "X" in observed:
            source = "nonstandard_polymer"
        trace = [r[3] for r in records]
        gap = any(
            "CA" in a and "CA" in b and float(a["CA"] - b["CA"]) > 4.5
            for a, b in zip(trace, trace[1:])
        )
        if not declared and gap:
            source = "coordinate_break"
        chains[name] = (seq, indices, source, records)
    require(chains, f"No protein polymer in {path.name}")
    return model, chains, len(s)


def atom_areas(res):
    total = sum(float(a.sasa) for a in res)
    sc = sum(float(a.sasa) for a in res if a.name not in BACKBONE)
    return total, sc


def compute(path, plddt, points):
    model, chains, nmodel = parse(path)
    calculator = ShrakeRupley(probe_radius=1.4, n_points=points)
    bad_context = any(
        all("CA" not in r[3] or len(r[3]) < 3 for r in rec) for _, _, _, rec in chains.values()
    )
    if not bad_context:
        calculator.compute(model)
    result = {}
    for name, (seq, positions, source, records) in chains.items():
        mask = (
            hotspot_mask(seq) if source not in ("coordinate_break", "nonstandard_polymer") else None
        )
        incomplete = sum(
            not {"CA", "C", "O", "N"} <= set(r.child_dict)
            or (aa != "G" and "CB" not in r)
            or len(set(r.child_dict) - {"OXT"}) < HEAVY.get(aa, 4)
            for _, aa, _, r in records
        )
        partial = (
            len(records) != len(seq)
            or incomplete > 0
            or source in ("coordinate_break", "nonstandard_polymer")
        )
        summary = dict(
            sequence_source=source,
            structure_models=nmodel,
            protein_chains=len(chains),
            observed_residues=len(records),
            coordinate_coverage=len(records) / len(seq),
            incomplete_residues=incomplete,
            structure_status="insufficient_atoms"
            if bad_context
            else ("partial" if partial else "ok"),
        )
        data = []
        if not bad_context:
            assembly = [atom_areas(r[3]) for r in records]
            if len(chains) > 1:
                calculator.compute(model[name])
        conf = []
        for j, (pos, (_, aa, auth, r)) in enumerate(zip(positions, records)):
            row = dict(
                seq_position=pos,
                residue=aa,
                auth_residue=auth,
                hotspot=int(mask[pos - 1]) if mask is not None else None,
            )
            if plddt and "CA" in r:
                v = float(r["CA"].bfactor)
                require(0 <= v <= 100, "Expected CA pLDDT in the 0 to 100 range")
                row["CA_pLDDT"] = v
                conf.append(v)
            if not bad_context:
                isolated, iso_sc = atom_areas(r)
                bound, bound_sc = assembly[j]
                row.update(
                    sasa_isolated_A2=isolated,
                    sasa_assembly_A2=bound,
                    sc_isolated_A2=iso_sc,
                    sc_assembly_A2=bound_sc,
                    buried_by_partners_A2=max(isolated - bound, 0),
                )
            data.append(row)
        if conf:
            summary["mean_CA_pLDDT"] = sum(conf) / len(conf)
        if not bad_context:
            summary["buried_by_partners_A2"] = sum(r["buried_by_partners_A2"] for r in data)
            for state in ("isolated", "assembly"):
                total = f"sasa_{state}_A2"
                side = f"sc_{state}_A2"
                summary[total] = sum(r[total] for r in data)
                summary["hydrophobic_" + side] = sum(
                    r[side] for r in data if r["residue"] in HYDROPHOBIC
                )
                if mask is not None:
                    summary["hotspot_" + side] = sum(r[side] for r in data if r["hotspot"])
            if mask is not None and summary["sasa_assembly_A2"] > 0:
                summary["hotspot_sc_fraction"] = (
                    summary["hotspot_sc_assembly_A2"] / summary["sasa_assembly_A2"]
                )
        result[name] = (seq, summary, data)
    return result


def read_chains(path, args, db):
    """A preview parses sequence mapping without loading or calculating surface areas."""
    if args.dry_run:
        _, parsed, _ = parse(path)
        chains = {
            name: (seq, {"sequence_source": source}, [])
            for name, (seq, _, source, _) in parsed.items()
        }
        return chains, {}, False

    filehash = checksum(path)
    cachekey = digest(
        canonical([VERSION, filehash, args.plddt, args.sasa_points, "protein-heavy-atoms-v3"])
    )
    if args.refresh:
        with db:
            db.execute("DELETE FROM surfaces WHERE id=?", (cachekey,))
        old = None
    else:
        old = db.execute("SELECT result FROM surfaces WHERE id=?", (cachekey,)).fetchone()
    if old:
        chains = json.loads(old[0])
    else:
        chains = compute(path, args.plddt, args.sasa_points)
        with db:
            db.execute("INSERT OR REPLACE INTO surfaces VALUES(?,?)", (cachekey, canonical(chains)))
    # Partner atoms affect exposure even when --chain hides their rows.
    # Derive the status from all cached summaries before selecting chains.
    statuses = {summary["structure_status"] for _, summary, _ in chains.values()}
    if "insufficient_atoms" in statuses:
        assembly_status = "insufficient_atoms"
    else:
        assembly_status = "ok" if statuses == {"ok"} else "partial"
    return chains, dict(structure_sha256=filehash, assembly_status=assembly_status), bool(old)


def matched_structures(path, expected):
    """A structure-only run gets identifiers from filenames. Matched inputs use sequence identity."""
    paths = coord_paths(path)
    targets = {job: seq for job, _, seq in expected}
    jobs = {}
    if targets:
        for job in targets:
            choices = [paths[k] for k in (job, job + "_model") if k in paths]
            if not choices and len(paths) == len(targets) == 1 and path.is_file():
                choices = list(paths.values())
            require(len(choices) == 1, f"{job}: need one structure with matching filename")
            jobs[job] = choices[0]
        require(len(set(jobs.values())) == len(jobs), "One structure matched multiple jobs")
    else:
        jobs = paths
    return jobs, targets


def collect_structures(args, expected):
    """Collect structure annotations for the detailed report."""
    jobs, targets = matched_structures(args.structure, expected)
    items = []
    by_chain = {}
    per_residue = []
    hits = 0
    db = None
    try:
        if not args.dry_run:
            cache = args.cache or args.out / "cache.sqlite"
            cache.parent.mkdir(parents=True, exist_ok=True)
            db = sqlite3.connect(cache, timeout=60)
            db.execute("CREATE TABLE IF NOT EXISTS surfaces (id TEXT PRIMARY KEY,result TEXT)")
        for job, path in jobs.items():
            chains, assembly, hit = read_chains(path, args, db)
            hits += int(hit)
            selected = [args.chain] if args.chain else list(chains)
            if targets:
                require(
                    len(selected) == 1,
                    f"{job}: select a single chain with --chain for paired FASTA input",
                )
            for name in selected:
                require(name in chains, f"{job}: missing chain {name}")
                require(re.fullmatch(r"[a-zA-Z0-9_.]+", name), f"Unsafe chain ID in {job}")
                seq, summary, rows = chains[name]
                if targets:
                    require(
                        seq == targets[job],
                        f"{job} chain {name}: sequence mismatch, "
                        "check the reference sequence, missing residues and chain ID",
                    )
                    if summary["sequence_source"] == "coordinate_break":
                        summary["sequence_source"] = "verified_input"
                items.append((job, name, seq))
                by_chain[job, name] = dict(summary, **assembly)
                per_residue.extend(dict(job=job, chain=name, **r) for r in rows)
    finally:
        if db is not None:
            db.close()
    return (
        items,
        by_chain,
        per_residue,
        dict(
            files=len(jobs),
            cache_hits=hits,
            model_index=1,
            probe_A=1.4,
            sphere_points=args.sasa_points,
            plddt=args.plddt,
        ),
    )
