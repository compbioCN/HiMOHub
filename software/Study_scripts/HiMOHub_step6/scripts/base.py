from pathlib import Path
import os, sys, re, csv, gzip, hashlib, json, itertools, math
from collections import defaultdict, Counter
import numpy as np
from scipy.sparse import load_npz
from scipy.stats import t, rankdata, false_discovery_control
from scipy.optimize import linear_sum_assignment

here = Path(__file__).resolve().parents[1]
os.chdir(here)
prev = here.parent / "HiMOHub_step5"
atlas = here / "atlas"
A = here.parent / "HiMOHub_phase3"
B = here.parent / "HiMOHub_phase3b"
F = here.parent / "HiMOHub_phase3_final"


def read(name):
    with (gzip.open if str(name).endswith(".gz") else open)(name, "rt", newline="") as h:
        yield from csv.DictReader(h, delimiter="\t")


def save(name, rows, fields=None):
    rows = iter(rows)
    first = next(rows, None)
    with (gzip.open if str(name).endswith(".gz") else open)(name, "wt", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields or list(first), delimiter="\t", lineterminator="\n")
        w.writeheader()
        if first:
            w.writerow(first)
        w.writerows(rows)


def group(rows, *columns):
    a = defaultdict(list)
    for r in rows:
        a[tuple(r[k] for k in columns)].append(r)
    return a


def adjust(rows, key="p", new="q"):
    v = []
    for a in rows:
        a[new] = ""
        if a.get(key, "") != "":
            v.append(a)
    if v:
        for a, q in zip(v, false_discovery_control([float(x[key]) for x in v])):
            a[new] = float(q)


def sha(p):
    with open(p, "rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def tag(s):
    return hashlib.sha256(s.encode()).hexdigest()[:20]


def seed(k):
    return int(tag(k)[:8], 16)


def unique(v):
    counts = Counter(v)
    return {g: i for i, g in enumerate(v) if g not in ["", "NA", "nan", "None"] and counts[g] == 1}


def levels(u):
    return [(u == k).astype(float) for k in sorted(set(u))[1:]]


def matrix(meta, adj):
    a = [np.ones(len(meta))]
    if adj != "none":
        for k in adj.split("+"):
            x = np.array([r[k] for r in meta])
            assert "" not in x, (k, meta[0])
            if len(set(x)) == 1:
                continue
            if k == "age":
                a.append(x.astype(float) - x.astype(float).mean())
            else:
                a.extend(levels(x))
    return np.column_stack(a)


LINS = ["MonoMac", "T", "B", "Epithelial"]
registry = list(read(prev / "cells/registry.tsv"))
main = [
    r
    for r in registry
    if r["lineage"] in LINS and (r["main"] == "1" or r["contrast"] in ("CD_ileum", "CD_activity"))
]


def locate(job):
    match = [
        r / job
        for r in (A / "analysis", B / "analysis", F / "geo/analysis", F / "extra/analysis")
        if (r / job / "counts.npz").is_file()
    ]
    assert len(match) == 1, job
    return match[0]


def get(job):
    p = locate(job)
    obs = list(read(p / "pseudobulk.tsv"))
    qc = {x["donor"]: x for x in read(p / "qc.tsv") if int(x["kept"]) >= 100}
    X = load_npz(p / "counts.npz").tocsr()
    genes = [r["symbol"] for r in read(p / "features.tsv.gz")]
    assert X.shape == (len(obs), len(genes))
    adj = next(read(p / "summary.tsv"))["adjust"]
    g = unique(genes)
    for r in [r for r in main if r["contrast"] == job]:
        s = [
            i
            for i, x in enumerate(obs)
            if x["lineage"] == r["lineage"]
            and x["donor"] in qc
            and int(x["cells"]) >= 20
            and int(x["umi"]) >= 10000
        ]
        m = [dict(obs[i], retained=int(qc[obs[i]["donor"]]["kept"])) for i in s]
        assert len({x["donor"] for x in m}) == len(m) == int(r["n1"]) + int(r["n0"]) and sum(
            x["arm"] == "case" for x in m
        ) == int(r["n1"])
        lib = np.array([int(x["umi"]) for x in m], float)
        x = X[s]
        assert np.allclose(x.sum(1).A1, lib)
        yield dict(r, adjust=adj), m, list(g), x[:, list(g.values())].toarray().astype(float), lib


if __name__ == "__main__":
    audit = []
    for (job,) in group(main, "contrast"):
        p = locate(job)
        for f in ("pseudobulk.tsv", "qc.tsv", "counts.npz", "features.tsv.gz", "summary.tsv"):
            audit.append(
                dict(job=job, path=str((p / f).relative_to(here.parent)), sha256=sha(p / f))
            )
        for r, m, g, X, lib in get(job):
            print(r["id"], job, r["lineage"], r["n1"], r["n0"], len(g), r["adjust"], flush=True)
    save("atlas/inputs.tsv", audit)
