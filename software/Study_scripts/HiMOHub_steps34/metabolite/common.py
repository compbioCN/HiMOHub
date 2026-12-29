from pathlib import Path
import csv, os, sys, ctypes, collections, hashlib, itertools, re, gzip, json, math

ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "scripts"))
os.environ.setdefault("SC_CACHE", str(here / ".cache"))
from p_scan import files, select, book

for v in files:
    if not v["p"].is_file():
        v["p"] = Path(v["path"])
os.chdir(here)
prev = here.parent.parent / "HiMOHub_phase3_final" / "multi"


def read(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(p, rows):
    rows = list(rows)
    p = Path(p)
    p.parent.mkdir(exist_ok=True, parents=True)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        w = csv.DictWriter(
            f, list(dict.fromkeys(k for r in rows for k in r)), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def code(a, b):
    return hashlib.sha256((a + "|" + str(b)).encode()).hexdigest()[:16]


def number(n):
    try:
        return float(n)
    except (TypeError, ValueError):
        return float("nan")


datasets = [
    v
    for v in files
    if (v["code"].startswith("ST") and v["name"].endswith(".mwTab.txt"))
    or (v["code"].startswith("MTBLS") and v["name"].startswith(("m_M", "s_M")))
    or (v["code"].startswith("OMIX0149") and v["name"].endswith(".xlsx"))
]
