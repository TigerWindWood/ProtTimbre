"""Five isolated-chain descriptors from complete, standard protein coordinates."""

import numpy as np
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB.Chain import Chain
from Bio.PDB.ic_data import residue_atom_bond_state
from Bio.PDB.SASA import ShrakeRupley

from .common import AA
from .structure import BACKBONE, HYDROPHOBIC

# Biopython lists side-chain atoms beyond CB by residue, with shared atoms under X.
_HEAVY = {
    aa: (BACKBONE - {"OXT"})
    | (set() if aa == "G" else {"CB"})
    | set(residue_atom_bond_state.get(aa, {}))
    for aa in AA
}
_RADII = {"N": 1.55, "C": 1.70, "O": 1.52, "S": 1.80}


def _distances(ca, area, hydro):
    """Compute C-alpha neighborhoods in blocks to bound temporary storage."""
    hydrophobic_area = area * hydro
    patch, pairs = 0.0, 0
    for start in range(0, len(ca), 256):
        block = slice(start, start + 256)
        delta = ca[block, None, :] - ca[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", delta, delta)
        # Exposed centers can have any identity. Include the center itself.
        centers = area[block] >= 5
        if centers.any():
            patch = max(patch, ((d2[centers] <= 100) @ hydrophobic_area).max())
        pairs += int(np.triu(d2 <= 64, k=start + 6).sum())
    return float(patch / area.sum()), 2 * pairs / len(ca)


def check(seq, records):
    """Validate one parsed chain without computing solvent accessibility."""
    if len(records) != len(seq):
        return "missing_residues"
    if len(seq) < 2:
        return "too_short"
    if set(seq) - AA or any(aa not in AA for _, aa, _, _ in records):
        return "nonstandard"
    if seq != "".join(aa for _, aa, _, _ in records):
        return "sequence_mismatch"

    previous = None
    positions = set()
    for label, aa, _, residue in records:
        if label is not None and previous is not None and label != previous + 1:
            return "missing_residues"
        previous = label
        if protein_letters_3to1.get(residue.resname) != aa:
            return "nonstandard"
        names = set(residue.child_dict) - {"OXT"}
        if names - _HEAVY[aa]:
            return "unexpected_atom"
        if _HEAVY[aa] - names:
            return "missing_atoms"
        for name in names:
            atom = residue[name]
            if atom.name != name or atom.element != name[0]:
                return "unexpected_atom"
            # Bio.PDB's KD tree requires every coordinate, including the probe
            # sphere, to lie inside (-1e6, 1e6) angstroms.
            if np.shape(atom.coord) != (3,) or not (np.abs(atom.coord) < 1e6 - 3.2).all():
                return "invalid_coordinates"
            point = tuple(atom.coord)
            if point in positions:
                return "invalid_coordinates"
            positions.add(point)

    ca = _alpha_carbons(records)
    bonds = np.linalg.norm(np.diff(ca, axis=0), axis=1)
    if not 3.1 < np.median(bonds) < 4.4 or (bonds > 4.5).any():
        return "chain_break"
    # A peptide bond can be missing even when adjacent C-alpha atoms are close.
    if any(a[3]["C"] - b[3]["N"] >= 1.8 for a, b in zip(records, records[1:])):
        return "chain_break"

    if set(seq) == {"G"}:
        return "no_exposed_sidechain"
    return "ok"


def _alpha_carbons(records):
    return np.array([r["CA"].coord for _, _, _, r in records], dtype=np.float64)


def describe(seq, records):
    """Return (features, status) for one chain from structure.parse, without mutating it."""
    status = check(seq, records)
    if status != "ok":
        return {}, status

    # ShrakeRupley writes atom.sasa, so use detached copies of just this chain.
    chain = Chain("A")
    for _, _, _, residue in records:
        copy = residue.copy()
        if "OXT" in copy:
            copy.detach_child("OXT")
        chain.add(copy)
    sr = ShrakeRupley(probe_radius=1.4, n_points=192, radii_dict=_RADII)
    sr.compute(chain)
    area = np.array([sum(a.sasa for a in r if a.name not in BACKBONE) for r in chain])
    if not (area >= 5).any():
        return {}, "no_exposed_sidechain"

    hydro = np.array([aa in HYDROPHOBIC for aa in seq])
    charge = np.array([aa in "DEKR" for aa in seq])
    ca = _alpha_carbons(records)
    patch, contacts = _distances(ca, area, hydro)
    rg = np.sqrt(((ca - ca.mean(axis=0)) ** 2).sum(axis=1).mean())
    return {
        "hp": float(area[hydro].sum() / area.sum()),
        "ch": float(area[charge].sum() / area.sum()),
        "patch": patch,
        "compact": float(rg / len(seq) ** (1 / 3)),
        "contacts": contacts,
    }, "ok"
