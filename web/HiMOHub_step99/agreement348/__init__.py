"""Compare archived donor tests within one reviewed pair of cell populations.

The index stores public gene order and flags only. No queries, chat data or
statistical refits are retained. One original study q value per model is used.
"""

import gzip
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
from urllib.parse import parse_qsl, urlencode

if __package__ and "." in __package__:
    from .. import studies342 as S
else:
    import studies342 as S

ROOT = Path(__file__).resolve().parent
INDEX = ROOT / "public348.json.gz"
PATH = "/api/agreement348.tsv"
MIME = "text/tab-separated-values; charset=utf-8"
PAIRS = (("PsO", "T"), ("PsO", "DC"), ("SSc", "Fibroblast"), ("SSc", "PI16"))
CRITERIA = ("q", "p", "p_only", "same")
CUTOFF = 0.05


def _pair(disease, cell):
    if not isinstance(disease, str) or not isinstance(cell, str) or (disease, cell) not in PAIRS:
        raise ValueError("Select one reviewed disease and cell population.")
    return disease + "_" + cell


def _models(disease, cell):
    models = [
        {k: v for k, v in r.items() if k != "position"}
        for r in S._models()
        if r["disease"] == disease and r["cell"] == cell
    ]
    if len(models) != 2 or models[0]["source"] == models[1]["source"]:
        raise ValueError("Two distinct registered sources are required.")
    a, b = models
    for k in (
        "cell",
        "clusters",
        "population",
        "mode",
        "tissue",
        "level",
        "unit",
        "design",
        "case",
        "ref",
        "adjustment",
        "exposure",
        "scale",
    ):
        if a[k] != b[k]:
            raise ValueError("The approved comparison definitions are no longer aligned.")
    return models


def _flags(results):
    if len(results) != 2 or results[0]["gene"] != results[1]["gene"]:
        raise ValueError("Gene or number of models differs.")
    a, b = results
    if a["status"] != "tested" or b["status"] != "tested":
        return "untested", False, False
    x, y = a["effect"], b["effect"]
    if x > 0 and y > 0:
        direction = "up"
    elif x < 0 and y < 0:
        direction = "down"
    elif x == 0 or y == 0:
        return "zero", False, False
    else:
        return "opposite", False, False
    return (direction, a["q"] < CUTOFF and b["q"] < CUTOFF, a["p"] < CUTOFF and b["p"] < CUTOFF)


@lru_cache(maxsize=1)
def _index():
    with gzip.open(INDEX, "rt", encoding="utf-8") as f:
        data = json.load(f)
    if data.get("format") != 1 or data.get("cutoff") != CUTOFF:
        raise ValueError("Unexpected study agreement index.")
    pairs = data["pairs"]
    if set(pairs) != {_pair(*x) for x in PAIRS}:
        raise ValueError("Unexpected clinical comparisons.")
    for disease, cell in PAIRS:
        rec = pairs[_pair(disease, cell)]
        if rec["models"] != _models(disease, cell):
            raise ValueError("Model definitions changed. Rebuild the study comparison.")
        lists = rec["lists"]
        if set(lists) != set(CRITERIA):
            raise ValueError("Missing comparison filter.")
        q, p, only, same = (set(lists[k]) for k in CRITERIA)
        if not q <= p <= same or only != p - q:
            raise ValueError("Inconsistent model thresholds.")
    return pairs


def query(disease, cell, criterion="q", limit=10, offset=0):
    """One population per call. q and p require the same direction and both values <0.05.

    p includes q. p_only contains the additional raw-P hits only. same includes all
    concordant nonzero estimates regardless of P. Rows contain both original fits.
    """
    key = _pair(disease, cell)
    if not isinstance(criterion, str) or criterion not in CRITERIA:
        raise ValueError("Select q, p, p_only or same.")
    if type(limit) is not int or type(offset) is not int or not 1 <= limit <= 100 or offset < 0:
        raise ValueError("Select 1 to 100 rows and a nonnegative offset.")
    rec = _index()[key]
    models = _models(disease, cell)
    order = rec["lists"][criterion]
    count = len(order)
    rows = []
    for gene in order[offset : offset + limit]:
        studies = S.query(disease, gene, cell)["rows"]
        direction, q, p = _flags(studies)
        if (
            direction not in ("up", "down")
            or not {"q": q, "p": p, "p_only": p and not q, "same": True}[criterion]
        ):
            raise ValueError("A study no longer matches the archived selection.")
        rows.append(dict(gene=gene, direction=direction, passes_q=q, passes_p=p, studies=studies))
    up = rec["up"][criterion]
    return dict(
        disease=disease,
        cell=cell,
        population=models[0]["population"],
        criterion=criterion,
        cutoff=CUTOFF,
        **rec["counts"],
        matches=count,
        up=up,
        down=count - up,
        offset=offset,
        limit=limit,
        rows=rows,
        models=models,
        scope=models[0]["scope"],
        caveat=models[0]["caveat"],
        download=PATH + "?" + urlencode({"disease": disease, "cell": cell}),
    )


@lru_cache(maxsize=4)
def _checked(path, size, mtime, ctime, digest):
    # Fingerprint only static public files. Do not cache their contents.
    h = sha256()
    with path.open("rb") as f:
        for data in iter(lambda: f.read(262144), b""):
            h.update(data)
    if h.hexdigest() != digest:
        raise ValueError("Study table integrity check failed.")
    return path


def download(disease, cell):
    """Path to the fixed, full union of tested genes, independent of display settings."""
    key = _pair(disease, cell)
    meta = _index()[key]
    path = ROOT / ("HiMOHub_agreement_" + key + ".tsv")
    if path.is_symlink():
        raise ValueError("Unexpected study table location.")
    status = path.stat()
    if status.st_size != meta["bytes"]:
        raise ValueError("Study table size changed.")
    return _checked(path, status.st_size, status.st_mtime_ns, status.st_ctime_ns, meta["sha256"])


def _chunks(path):
    with path.open("rb") as f:
        yield from iter(lambda: f.read(131072), b"")


def endpoint(handler, u):
    """Optional Handler30 integration. Do not flatten the query before validation."""
    if handler.command != "GET":
        return handler.send(405, "GET required.")
    try:
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=2)
        if u.path != PATH or u.fragment or len(args) != 2 or set(dict(args)) != {"disease", "cell"}:
            raise ValueError("Unexpected study question.")
        table = download(**dict(args))
    except ValueError:
        return handler.send(400, "Select one available disease and cell population.")
    return handler.stream(table.name, MIME, _chunks(table))
