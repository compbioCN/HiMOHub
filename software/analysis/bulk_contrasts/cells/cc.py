"""Shared readers. No writes outside this analysis directory."""

from pathlib import Path
import csv, gzip, sqlite3, os, ctypes, hashlib, json, collections, itertools, math
from collections import Counter, defaultdict

if hasattr(ctypes.CDLL(None), "prctl"):
    ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
WD = Path(__file__).resolve().parent
ROOT = WD.parent.parent
os.chdir(WD)
A = Path(os.getenv("HIMO_STUDY_ATLAS", ROOT / "study_atlas"))
B = Path(os.getenv("HIMO_SHARED_CONTROLS", ROOT / "shared_controls"))
F = Path(os.getenv("HIMO_STUDY_HARMONIZATION", ROOT / "study_harmonization"))
D = Path(os.getenv("HIMO_ASSAY_COMPARISONS", ROOT / "assay_comparisons"))
K = D / "spatial"


def read(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(p, rows, fields=None):
    it = iter(rows)
    first = next(it, None)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        if not fields and not first:
            raise ValueError(p)
        w = csv.DictWriter(f, fields or list(first), delimiter="\t", lineterminator="\n")
        w.writeheader()
        if first is not None:
            w.writerow(first)
        w.writerows(it)


def db():
    con = sqlite3.connect(
        (F / "HiMOHub_atlas.sqlite").resolve().as_uri() + "?mode=ro&immutable=1", uri=True
    )
    con.row_factory = sqlite3.Row
    con.execute("pragma temp_store=MEMORY")
    return con


def savejson(path, obj):
    Path(path).write_text(
        json.dumps(obj, ensure_ascii=False, indent=2, default=lambda x: x.item(), allow_nan=False)
        + "\n"
    )


import numpy as np
from scipy.stats import t, chi2, false_discovery_control as bh


def adjust(rows, field="p", new="q", method="bh"):
    a = [r for r in rows if r[field] not in ("", None)]
    for r in rows:
        r[new] = ""
    if not a:
        return
    p = np.array([float(r[field]) for r in a])
    if method == "holm":
        ix = np.argsort(p)
        q = np.empty(len(a))
        q[ix] = np.minimum(1, np.maximum.accumulate(p[ix] * np.arange(len(ix), 0, -1)))
    else:
        q = bh(p, method=method)
    for r, u in zip(a, q):
        r[new] = u


GEN = {r["gene"]: int(r["direction"]) for r in read(D / "integration/candidates.tsv")}
REN = {r["gene"]: 1 for r in read(D / "integration/kidney.tsv") if float(r["q"]) < 0.05}
PAN = {r["program"]: r["symbols"].split() for r in read(F / "scripts/programs.tsv")}
assert len(GEN) == 104 and len(REN) == 12 and len(PAN) == 8


def label(g):
    return "|".join(
        k for k, v in [("candidate104", GEN), ("kidney12", REN), *PAN.items()] if g in v
    )
