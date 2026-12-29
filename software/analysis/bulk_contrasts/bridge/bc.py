from pathlib import Path
import os, csv, gzip, ctypes, collections, sqlite3, re, json, math, itertools, hashlib
from collections import Counter, defaultdict

if hasattr(ctypes.CDLL(None), "prctl"):
    ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
wd = Path(__file__).resolve().parent
os.chdir(wd)
root = wd.parent.parent
C = wd.parent / "cells"
F = Path(os.getenv("HIMO_STUDY_HARMONIZATION", root / "study_harmonization"))
B = Path(os.getenv("HIMO_SHARED_CONTROLS", root / "shared_controls"))
A = Path(os.getenv("HIMO_STUDY_ATLAS", root / "study_atlas"))
D = Path(os.getenv("HIMO_ASSAY_COMPARISONS", root / "assay_comparisons"))
import numpy as np
from scipy.stats import false_discovery_control as bh, rankdata, t


def rows(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(p, rs):
    it = iter(rs)
    r = next(it)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        w = csv.DictWriter(f, list(r), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(r)
        w.writerows(it)


def save(p, d):
    Path(p).write_text(
        json.dumps(d, indent=2, ensure_ascii=False, default=lambda x: x.item(), allow_nan=False)
        + "\n"
    )


def adjust(rs, k="p", q="q"):
    v = [r for r in rs if r[k] != ""]
    for r in rs:
        r[q] = ""
    if v:
        for r, a in zip(v, bh([float(t[k]) for t in v])):
            r[q] = a


def db():
    s = sqlite3.connect(
        (F / "HiMOHub_atlas.sqlite").resolve().as_uri() + "?mode=ro&immutable=1", uri=True
    )
    s.row_factory = sqlite3.Row
    s.execute("pragma temp_store=MEMORY")
    return s


co = db()
ex = co.execute
refs = {r["gene"]: r["focus"] for r in rows(C / "candidate_index.tsv")}
saliva = {r["gene"] for r in rows(B / "multi/saliva_concordance.tsv")}
program = {r["program"]: r["symbols"].split() for r in rows(F / "scripts/programs.tsv")}
targets = set(refs) | saliva | set(itertools.chain.from_iterable(program.values()))


def lab(g):
    return "|".join(
        dict.fromkeys(
            s
            for s in [
                *refs.get(g, "").split("|"),
                "paired_saliva20" if g in saliva else "",
                *(a for a, b in program.items() if g in b),
            ]
            if s
        )
    )


def getpath(v):
    fid = v["file_id"]
    fp = (
        Path(os.getenv("HIMO_OBJECTS", root / "HiMOHub_downstream/objects"))
        / fid[:2]
        / fid
        / v["filename"]
    )
    assert fp.stat().st_size == int(v["bytes"])
    with fp.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == v["sha256"]
    return fp
