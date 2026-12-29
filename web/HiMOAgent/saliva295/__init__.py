"""Exact protein model lookups restricted to PXD043901 and Allen plasma Olink."""

from copy import deepcopy
from functools import lru_cache
from pathlib import Path
import gzip, hashlib, json, re

_ROOT = Path(__file__).resolve().parent
_CODES = {
    "Perio": (
        {"perio", "periodontitis", "牙周炎"},
        {"saliva", "唾液", "口水"},
        "35458b757cbc6c2e7a8c1525cc937d5e5b3b881d87705e627ee4a52de36302a4",
    ),
    "RA": (
        {"ra", "rheumatoid arthritis", "类风湿关节炎"},
        {"plasma", "血浆"},
        "79367dfde5edffcc6c1156061bb8adde89f949fb95e4969d68a822d5e4484cd7",
    ),
}


@lru_cache(maxsize=2)
def _load(dx):
    buf = (_ROOT / (dx + ".json.gz")).read_bytes()
    if hashlib.sha256(buf).hexdigest() != _CODES[dx][2]:
        raise ValueError("Public protein results checksum mismatch.")
    return json.loads(gzip.decompress(buf))


def lookup(gene, disease, tissue):
    """None for an unsupported scope. Empty rows mean no matching tested effect.

    Each row represents one assay in one model. All eligible assays are
    retained separately. The two PXD contrasts use the same individuals.
    """
    if not all(isinstance(v, str) and 0 < len(v) <= 96 for v in (gene, disease, tissue)):
        return None
    symbol = gene.strip()
    if not re.fullmatch("[A-Za-z][A-Za-z0-9-]*", symbol):
        return None
    dx = next(
        (
            k
            for k, (d, t, _) in _CODES.items()
            if disease.strip().lower() in d and tissue.strip().lower() in t
        ),
        None,
    )
    if not dx:
        return None
    data = _load(dx)
    symbol = symbol.upper()
    models = data["models"]
    rows = [{**models[hit["key"]], **hit} for hit in data["hits"].get(symbol, ())]
    assays = data["assays"].get(symbol, [])
    return deepcopy(
        dict(
            data["study"],
            gene=symbol,
            models=list(models.values()),
            rows=rows,
            assays=assays,
            coverage="tested" if rows else "matrix_only" if assays else "no_exact_label",
        )
    )
