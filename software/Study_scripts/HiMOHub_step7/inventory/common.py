from pathlib import Path
import os, csv, sys, gzip, json, hashlib, itertools, re, statistics, collections
from collections import defaultdict, Counter

here = Path(__file__).resolve().parent
os.chdir(here)
W = here.parent
H = here.parents[1]
P = H / "HiMOHub_phase1/tables"
A = H / "HiMOHub_phase3"
B = H / "HiMOHub_phase3b"
F = H / "HiMOHub_phase3_final"
M = H / "HiMOHub_steps34"
S = H / "HiMOHub_step5"
R = H / "HiMOHub_step6"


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
phases = {"phase3": A, "phase3b": B, "geo": F / "geo", "extra": F / "extra"}
