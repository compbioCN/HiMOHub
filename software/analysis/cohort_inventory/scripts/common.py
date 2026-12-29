from pathlib import Path
import os, sys, re, csv, gzip, hashlib, json, itertools, math
from collections import defaultdict, Counter
import numpy as np
from scipy.sparse import load_npz
from scipy.stats import t, rankdata, false_discovery_control
from scipy.optimize import linear_sum_assignment

here = Path(__file__).resolve().parents[1]
os.chdir(here)
prev = here.parent / "bulk_contrasts"
atlas = here / "atlas"
A = here.parent / "study_atlas"
B = here.parent / "shared_controls"
F = here.parent / "study_harmonization"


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


S = here.parent / "program_transfer"
D = here.parent / "assay_comparisons"
I = here.parent / "source_registry"


def folders():
    for name, p in [
        ("v1", A / "analysis"),
        ("v2", B / "analysis"),
        ("geo", F / "geo/analysis"),
        ("extra", F / "extra/analysis"),
        ("geoD", F / "geo/descriptive"),
        ("extraD", F / "extra/descriptive"),
        ("oldD", B / "geo/descriptive"),
        ("sens", D / "repair/sensitivity/analysis"),
        ("combat", F / "combat/analysis"),
        ("fine", F / "fine/analysis"),
    ]:
        for f in sorted(p.glob("*/counts.npz")):
            yield name, f.parent.name, f.parent


if __name__ == "__main__":
    summary = []
    ts = []
    for key, j, d in folders():
        z = next(read(d / "summary.tsv"))
        v = list(read(d / "pseudobulk.tsv"))
        summary.append(
            dict(
                layer=key,
                job=j,
                project=z["source"],
                disease_id=z["disease_id"],
                tissue=z["tissue"],
                adjust=z["adjust"],
                suspension=z["suspension"],
                n=len(v),
                genes=z["genes"],
                cells=sum(int(x["cells"]) for x in v),
                header=" ".join(v[0]),
                symbol=" ".join(next(read(d / "features.tsv.gz"))),
            )
        )
        for (l,), g in group(v, "lineage").items():
            passed = [x for x in g if int(x["cells"]) >= 20 and int(x["umi"]) >= 10000]
            ts.append(
                dict(
                    layer=key,
                    job=j,
                    lineage=l,
                    n=len(g),
                    k=len(passed),
                    cells=sum(int(x["cells"]) for x in g),
                )
            )
    save("logs/summary.tsv", summary)
    save("logs/measure.tsv", ts)
    print(
        Counter(z["layer"] for z in summary),
        Counter(x["adjust"] for x in summary),
        Counter(x["symbol"] for x in summary),
    )
    for l in [False, True]:
        b = [x for x in ts if (x["layer"] == "fine") == l]
        print(len(b), {n: sum(z["k"] >= n for z in b) for n in [4, 8, 12, 18, 25, 40]})
mix = {"All_captured", "Immune_aggregate", "Other", "Myeloid_mixed", "Other_stroma", "Glia"}


def pref(key, j):
    return key + "__" + j


def desc(key, j):
    return key.endswith("D") or key == "combat" or j == "Pulp"


_blocks = (
    {r["job"]: r["block"] for r in read("inventory/jobs.tsv")}
    if Path("inventory/jobs.tsv").exists()
    else {}
)


def block(j, s):
    if j in _blocks:
        return _blocks[j]
    groups = [
        [
            "CD_ibdverse",
            "CD_ileum",
            "CD_activity",
            "CD_paired",
            "CD_EP",
            "CD_LP",
            "CD_stroma",
            "CD_sigmoid",
            "UC_sigmoid",
        ],
        ["COPD_lung_geo", "IPF_lung_geo"],
        ["CD_monocytes", "UC_monocytes"],
        ["ADem_cortex", "Park_cortex", "ASCVD_cortex"],
        ["Emp_immune", "Emp_nonimmune"],
        ["AD_skin", "AD_paired", "AD_skin_T"],
    ]
    for x in groups:
        if j in x:
            return "family_" + x[0]
    return s


def populations(l):
    p, _, v = l.partition("|")
    x = v.lower()
    if not v:
        return p
    names = [
        ("regulatory", "Treg"),
        ("t_reg", "Treg"),
        ("gamma-delta", "gdT"),
        ("invariant t", "MAIT"),
        ("nk t", "NKT"),
        ("cd8", "CD8 T"),
        ("cd4", "CD4 T"),
        ("cytotoxic t", "Cytotoxic T"),
        ("t_cytotoxic", "Cytotoxic T"),
        ("naive t", "Naive T"),
        ("alveolar", "Alveolar macrophage" if p == "MonoMac" else v),
        ("tissue-resident macrophage", "Resident macrophage"),
        ("macrophage", "Macrophage"),
        ("non-classical", "Non-classical monocyte"),
        ("ncmonocyte", "Non-classical monocyte"),
        ("cd14-low", "Non-classical monocyte"),
        ("classical monocyte", "Classical monocyte"),
        ("cmonocyte", "Classical monocyte"),
        ("monocyte", "Monocyte"),
        ("goblet", "Goblet"),
        ("keratinocyte", "Keratinocyte"),
        ("paneth", "Paneth"),
        ("best4", "BEST4+"),
        ("enterocyte", "Enterocyte"),
        ("tuft", "Tuft"),
        ("ciliated", "Ciliated"),
        ("club", "Club"),
        ("fibroblast", "Fibroblast"),
    ]
    for z, w in names:
        if z in x:
            return w
    return v


def prepare(arg):
    key, j, d = arg
    z = next(read(d / "summary.tsv"))
    m = list(read(d / "pseudobulk.tsv"))
    qc = {a["donor"]: a for a in read(d / "qc.tsv")}
    C = load_npz(d / "counts.npz").tocsr()
    feat = unique([v["symbol"].strip() for v in read(d / "features.tsv.gz")])
    g = list(feat)
    assert len(m) == C.shape[0]
    assert np.allclose(C.sum(1).A1, [int(a["umi"]) for a in m]), (key, j)
    return z, m, qc, g, C[:, list(feat.values())].tocsr()
