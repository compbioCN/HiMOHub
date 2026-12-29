"""Exact public tissue mass-spectrometry results. No RNA or alias substitution."""

from copy import deepcopy
from functools import lru_cache
from pathlib import Path
import gzip
import hashlib
import json
import re

_HERE = Path(__file__).resolve().parent
_PAIRS = {
    "UC": (
        {"uc", "ulcerative colitis", "溃疡性结肠炎"},
        {"colon", "colonic mucosa", "colon mucosa", "结肠", "结肠黏膜", "结肠粘膜"},
    ),
    "PsO": (
        {"pso", "psoriasis", "银屑病", "牛皮癣"},
        {"skin", "lesional skin", "皮肤", "皮损皮肤"},
    ),
}


@lru_cache(maxsize=2)
def _index(dx):
    report = json.loads((_HERE / "manifest.json").read_text(encoding="utf-8"))[dx]
    packed = (_HERE / (dx + ".json.gz")).read_bytes()
    if hashlib.sha256(packed).hexdigest() != report["sha256"]:
        raise ValueError("Protein index checksum mismatch.")
    payload = json.loads(gzip.decompress(packed))
    if (
        len(payload["rows"]) != report["rows"]
        or payload["study"]["dx"] != dx
        or payload["study"]["assay"] != "Tissue proteomics"
    ):
        raise ValueError("Protein index metadata mismatch.")
    return payload


def lookup(gene, disease, tissue):
    """Return one independent evidence dictionary or None for an unsupported query.

    n_case/n_ref describe participants in the original study design.
    n_quantified is the protein-specific sample total across arms when known.
    fc is a case/reference abundance ratio, never a log fold change.
    """
    if not all(isinstance(v, str) and 0 < len(v) <= 96 for v in (gene, disease, tissue)):
        return None
    symbol = gene.strip()
    if not re.fullmatch("[a-zA-Z][a-zA-Z0-9-]*", symbol):
        return None
    dx = next(
        (
            k
            for k, (d, t) in _PAIRS.items()
            if disease.strip().lower() in d and tissue.strip().lower() in t
        ),
        None,
    )
    if not dx:
        return None
    index = _index(dx)
    hit = index["rows"].get(symbol.upper())
    if hit is None:
        return None
    rec = dict(index["study"])
    rec.update(zip(index["fields"], hit, strict=True))
    return deepcopy(rec)
