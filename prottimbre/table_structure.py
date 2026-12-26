"""Extract monomers independently of the sequence cache and annotate table rows."""

import math

from . import geometry
from .common import require
from .inputs import validate_items
from .structure import matched_structures, parse
from .structure_scores import score_pairs

FEATURES = {
    "hp": "surface_hydrophobic_fraction",
    "ch": "surface_charged_fraction",
    "patch": "hydrophobic_patch_fraction",
    "compact": "normalized_Rg_A",
    "contacts": "nonlocal_contacts_per_residue",
}
SCORES = {
    "stack": "ensemble_seq",
    "stack_3d": "ensemble_3d",
    "net_lr": "netsolp_calibrated_seq",
    "net_3d": "netsolp_calibrated_3d",
}


def structure_inputs(args, expected):
    """Keep exactly one selected protein chain per file, in input order."""
    jobs, targets = matched_structures(args.structure, expected)
    items, annotations = [], {}
    for job, path in jobs.items():
        if args.cache:
            require(args.cache.resolve() != path.resolve(), "Cache path overlaps structure")
        _, chains, count = parse(path)
        require(args.chain or len(chains) == 1, f"{job}: select one protein with --chain")
        chain = args.chain or next(iter(chains))
        require(chain in chains, f"{job}: missing chain {chain}")
        seq, _, source, records = chains[chain]
        validate_items([(job, chain, seq)])
        if targets:
            require(targets[job] == seq, f"{job} chain {chain}: sequence mismatch")
            if source == "coordinate_break":
                source = "verified_input"
        items.append((job, chain, seq))
        if args.dry_run:
            features, status = {}, geometry.check(seq, records)
        else:
            features, status = geometry.describe(seq, records)
        info = dict(
            chain=chain,
            sequence_source=source,
            structure_models=count,
            structure_status=status,
            features=features,
        )
        if args.plddt:
            values = [r["CA"].bfactor for _, _, _, r in records if "CA" in r]
            require(all(0 <= x <= 100 for x in values), f"{job}: pLDDT outside 0–100")
            if len(values) == len(seq):
                info["mean_CA_pLDDT"] = math.fsum(values) / len(values)
        annotations[job] = info
    return items, annotations


def annotate(row, info, distilled):
    features = info["features"]
    row.update({key: value for key, value in info.items() if key != "features"})
    row.update({FEATURES[k]: v for k, v in features.items()})
    issues = []
    if info["structure_status"] != "ok":
        issues.append("structure=" + info["structure_status"])
    if distilled:
        scores = score_pairs(row, features)
        row.update({SCORES[k]: v for k, v in scores.items()})
    elif row.get("solubility") is not None:
        issues.append("paired_scores=requires_distilled")
    row["issues"] = ",".join(filter(None, [row["issues"], *issues]))
