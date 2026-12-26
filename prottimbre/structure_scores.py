"""Frozen NESG solubility comparisons with and without monomer geometry.

The 370 retained calibration rows were used for each L2 logistic fit (C=0.1).
Cutoffs use grouped out-of-fold scores at a calibration sensitivity target of 80%.
Source: ProtTimbre NESG 3D comparison, locked.json, SHA-256
8643acef987c652dce5fafaa71ac233b9c1bc285597bdf0eac320f3ca9715daf.
"""

import math

from .adapters import num

CUTOFFS = {
    "net_lr": 0.6030105865628722,
    "net_3d": 0.6073415844223224,
    "stack": 0.5755959505093443,
    "stack_3d": 0.5952467974681444,
}

# Field, training mean, training standard deviation. Keep the univariate fit's
# separately recorded scaling to preserve the original floating-point values.
_NET = (("solubility", 0.7393558325292593, 0.1750744076196363),)
_SEQUENCE = (
    ("solubility", 0.7393558325292591, 0.17507440761963627),
    ("plm_sol", 0.5967433858964895, 0.18284064461176408),
    ("oracle_sol", 0.607987294285684, 0.16545217796600473),
    ("protein_sol", 0.5529540540540543, 0.1997317269585253),
    ("wh_margin", 0.11859083689582987, 1.2925658225426016),
)
_GEOMETRY = (
    ("hp", 0.26967406544971717, 0.056229773403591705),
    ("ch", 0.45316086707966274, 0.08395277674580903),
    ("patch", 0.059176888142828975, 0.029054004713835808),
    ("compact", 3.307047510420322, 0.6800339617338201),
    ("contacts", 2.9987055424928823, 1.2339271016364146),
)
# Intercept, ordered inputs, coefficients on standardized inputs.
_FITS = {
    "net_lr": (0.6507197291235765, _NET, (0.8676087377432804,)),
    "net_3d": (
        0.6597440845115359,
        _SEQUENCE[:1] + _GEOMETRY,
        (
            0.8292066197668834,
            -0.31749175146254166,
            0.1546460268633592,
            0.014823338361567549,
            0.05631306085294538,
            -0.034437923400041426,
        ),
    ),
    "stack": (
        0.6784891796095647,
        _SEQUENCE,
        (
            0.7570524497399851,
            0.09061778519121462,
            0.10106980431126524,
            0.0782924635802916,
            0.08764238357098605,
        ),
    ),
    "stack_3d": (
        0.6796003694077939,
        _SEQUENCE + _GEOMETRY,
        (
            0.7451064374033995,
            0.12182036390127367,
            0.07848066648927614,
            0.13754426731967806,
            0.09917681369080815,
            -0.2930095354884476,
            0.07344614875299008,
            -0.0980704247742622,
            0.013487203291060405,
            0.02530273390952171,
        ),
    ),
}


def score_pairs(row, features):
    """Return continuous scores for complete inputs. The caller checks NetSolP-D provenance."""
    values = {k: row.get(k) for k, _, _ in _SEQUENCE}
    values.update({k: features.get(k) for k, _, _ in _GEOMETRY})
    scores = {}
    for name, (intercept, fields, weights) in _FITS.items():
        if any(values[k] in (None, "") for k, _, _ in fields):
            continue
        terms = []
        for (key, mean, sd), weight in zip(fields, weights, strict=True):
            bounded = key not in ("wh_margin", "compact", "contacts")
            value = num(values[key], prob=bounded)
            terms.append(weight * ((value - mean) / sd))
        logit = intercept + math.fsum(terms)
        exp = math.exp(-abs(logit))
        scores[name] = (1 if logit >= 0 else exp) / (1 + exp)
    return scores
