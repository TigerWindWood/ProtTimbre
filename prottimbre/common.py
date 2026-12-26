"""Stable field names and serialization."""

import hashlib
import json
from pathlib import Path

from . import __version__

VERSION = __version__

AA = set("ACDEFGHIKLMNPQRSTVWY")
COLUMNS = "job property evidence value unit context source replicate".split()
TOOLS = ("descriptors", "aggrescan", "netsolp", "deepstabp", "stoic")
SOLUBILITY_TOOLS = ("oracle_sol", "plm_sol", "protein_sol", "wh_margin")
FIELDS = {
    **{name: [name] for name in SOLUBILITY_TOOLS},
    "descriptors": [
        "MW_Da",
        "pI",
        "charge",
        "GRAVY",
        "aromatic_fraction",
        "epsilon280_reduced",
        "epsilon280_oxidized",
    ],
    "aggrescan": ["Na4vSS", "NnHS", "nHS"],
    "netsolp": ["solubility", "usability"],
    "deepstabp": ["Tm_C"],
    "stoic": ["copies", "top1_score", "top3"],
}
# Each property contributes one primary prediction to biophysics.tsv.
ENDPOINTS = {
    "solubility": ("netsolp", "solubility", "score", "E. coli expressed protein, solubility S"),
    "soluble_expression": (
        "netsolp",
        "usability",
        "score",
        "E. coli usability U, expression and solubility proxy",
    ),
    "aggregation": ("aggrescan", "Na4vSS", "score", "sequence Na4vSS, protpy window=psico"),
    "thermal_stability": ("deepstabp", "Tm_C", "degC", "TPP apparent Tm"),
    "oligomeric_state": (
        "stoic",
        "copies",
        "category",
        "isolated chain, predicted homomer copy number",
    ),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data.encode()).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))
