from pathlib import Path
import csv, os, sys, gzip, json, time, hashlib, collections, shutil
from collections import Counter, defaultdict

root = Path(__file__).resolve().parents[1]
os.chdir(root)
project_root = Path(os.environ.get("HIMOHUB_PROJECT_ROOT") or root.parent).expanduser().resolve()
old = project_root / "cohort_inventory"
inv = old / "inventory"
phase = project_root / "source_registry"


def read(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(p, rows, fields=None):
    rows = iter(rows)
    r = next(rows, None)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(r), delimiter="\t", lineterminator="\n")
        w.writeheader()
        if r:
            w.writerow(r)
        w.writerows(rows)


def tag(v):
    return hashlib.sha256(v.encode()).hexdigest()[:20]


projects = {x["project"]: x for x in read(inv / "projects.tsv") if x["scope"] == "RNA"}
O = {x["file_id"]: x for x in read(inv / "obs_index.tsv")}


def filelist():
    return {x["file_id"]: x for x in read(phase / "tables/manifest.tsv") if x["file_id"] in O}


cids = set(r["file_id"] for r in read(old / "cells/shards.tsv"))
if __name__ == "__main__":
    a = filelist()
    for lev in ("original", "positive", "missing", "zero"):
        s = [
            (j, x)
            for j, x in O.items()
            if (
                "original"
                if j in cids
                else "missing"
                if not x["nprimary"]
                else "positive"
                if int(x["nprimary"]) > 0
                else "zero"
            )
            == lev
        ]
        print(
            lev,
            len(s),
            sum(int(a[j]["expected_bytes"]) for j, x in s) / 1e9,
            sum(int(x["n"]) for j, x in s),
            sum(int(x["nprimary"] or 0) for j, x in s),
        )
        print(Counter(projects.get(x["project"], {}).get("level") for j, x in s))
