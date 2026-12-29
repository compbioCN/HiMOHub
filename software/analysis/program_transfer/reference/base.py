from pathlib import Path
import csv, sys, json, os, gzip, hashlib, re, sqlite3, collections, itertools
from collections import Counter, defaultdict

wd = Path(__file__).resolve().parent
os.chdir(wd)
root = wd.parent.parent
U = root / "bulk_contrasts"
T = root / "source_registry" / "tables"
P2 = root / "discovery_cohort"
A = root / "study_atlas"
B = root / "shared_controls"
F = root / "study_harmonization"
S = root / "assay_comparisons"


def rd(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as h:
        yield from csv.DictReader(h, delimiter="\t")


def save(p, rows):
    it = iter(rows)
    r = next(it)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as h:
        w = csv.DictWriter(h, list(r), delimiter="\t", quoting=csv.QUOTE_NONE, lineterminator="\n")
        w.writeheader()
        w.writerow(r)
        w.writerows(it)


def dig(v):
    return hashlib.sha256(v.encode()).hexdigest()[:20]


def db(f):
    a = sqlite3.connect(f.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    a.row_factory = sqlite3.Row
    return a


R = list(rd(U / "cells/registry.tsv"))
M = [x for x in R if x["main"] == "1"]
D = [x for x in R if x["contrast"] in ("CD_ileum", "CD_activity")]
L = M + D
Fid = {x["file_id"]: x["contrast"] for x in L}
man = {r["file_id"]: r for r in rd(T / "manifest.tsv") if r["file_id"] in Fid}


def path(job):
    (p,) = [
        q / job
        for q in [A / "analysis", B / "analysis", F / "geo/analysis", F / "extra/analysis"]
        if (q / job / "qc.tsv").exists()
    ]
    return p
