from pathlib import Path
import os, csv, sys, gzip, json, hashlib, itertools, re, statistics, collections
from collections import defaultdict, Counter

here = Path(__file__).resolve().parent
os.chdir(here)
W = here.parent
H = here.parents[1]
P = H / "source_registry/tables"
A = H / "study_atlas"
B = H / "shared_controls"
F = H / "study_harmonization"
M = H / "assay_comparisons"
S = H / "bulk_contrasts"
R = H / "program_transfer"


def read(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as h:
        yield from csv.DictReader(h, delimiter="\t")


def save(path, a, keys=None):
    a = iter(a)
    first = next(a)
    with (gzip.open if str(path).endswith(".gz") else open)(path, "wt", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys or list(first), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(first)
        w.writerows(a)


def key(path, key="file_id"):
    return {z[key]: z for z in read(path)}


def group(items, k):
    out = defaultdict(list)
    for x in items:
        out[x[k]].append(x)
    return out


def union(items):
    return "|".join(sorted(set(str(x) for x in items if x)))


def tag(k):
    return hashlib.sha256(k.encode()).hexdigest()[:20]


def ti(s):
    return int(s) if s else 0


sc = "单细胞/单核"
other = "单细胞表面"
allproj = key(F / "inventory/project.tsv", "project")
projects = {k: v for k, v in allproj.items() if sc in v["modality"] or other in v["modality"]}
links = [
    z
    for z in read(P / "links.tsv")
    if z["project"] in projects and (sc in z["modality"] or other in z["modality"])
]
ids = {z["file_id"] for z in links}


def fetch(p):
    return {z["file_id"]: z for z in read(p) if z["file_id"] in ids}


manifest = fetch(P / "manifest.tsv")
index = fetch(P / "file_index.tsv")
probes = fetch(P / "probes.tsv")
h5 = fetch(P / "h5_inventory.tsv")
mtx = fetch(P / "mtx_qc.tsv")
st = key(P / "studies.tsv", "project")
registry = {z["project"]: z for k in ("geo", "extra") for z in read(F / k / "registry.tsv")}
phases = {"study_atlas": A, "shared_controls": B, "geo": F / "geo", "extra": F / "extra"}
