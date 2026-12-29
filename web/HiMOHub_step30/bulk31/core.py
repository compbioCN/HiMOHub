"""Shared study-level statistics. Only anonymous matrix rows and coded fields are exposed."""

from pathlib import Path
from scipy import stats
import csv, numpy as np, json

W = Path(__file__).resolve().parent
S = W / "sources"
D = W / "data"
D.mkdir(exist_ok=True)
V = W.parent
A = W.parents[1]
P = A / "HiMOHub_step14/omics"
B = V / "sc30/bulk"
reg = {
    r["idx"]: r
    for r in json.loads((V / "index/catalog.json").read_text())["rows"]
    if r["assay"] in ("Bulk RNA", "Microarray")
}
tests = {
    v["key"]: v
    for f in ("legacy", "bulk")
    for v in json.loads((P / (f + ".json")).read_text())
    if v["assay"] in ("Microarray", "Bulk RNA", "array", "bulk_RNA")
}
models = json.loads((B / "manifest.json").read_text())


def matrix(k):
    if k in models:
        ids = (B / (k + ".genes")).read_text().splitlines()
        return np.load(B / (k + ".npy"), mmap_mode="r"), ids, ids
    with (S / (k + ".txt")).open() as f:
        ids, genes = zip(*(line.rstrip("\n").split("\t") for line in f))
    return np.load(S / (k + ".npy"), mmap_mode="r"), list(ids), list(genes)


def transformed(k, m, allrows=False):
    x = matrix(k)[0] if allrows else np.load(S / (k + ".npy"), mmap_mode="r")
    if m["transformed"]:
        return np.load(D / (k + ".npy"), mmap_mode="r")
    return x


def tag(a):
    if a is None:
        return None
    if isinstance(a, (bytes, np.bytes_)):
        return a.decode()
    if isinstance(a, (np.integer, int)):
        return int(a)
    if isinstance(a, (np.floating, float)):
        return float(a) if np.isfinite(a) else None
    return str(a)


def diff(x, pos, neg, paired=False):
    a = x[:, pos].astype(float)
    b = x[:, neg].astype(float)
    if paired:
        ab = a - b
        n = np.isfinite(ab).sum(1)
        eff = np.nanmean(ab, axis=1)
        va = np.nanvar(ab, axis=1, ddof=1) / np.maximum(1, n)
        df = n - 1
        se = np.sqrt(va)
        use = n >= 3
    else:
        n = np.isfinite(a).sum(1)
        nr = np.isfinite(b).sum(1)
        eff = np.nanmean(a, axis=1) - np.nanmean(b, axis=1)
        va = np.nanvar(a, axis=1, ddof=1) / np.maximum(1, n)
        vb = np.nanvar(b, axis=1, ddof=1) / np.maximum(1, nr)
        df = (va + vb) ** 2 / np.maximum(
            1e-250, va**2 / np.maximum(1, n - 1) + vb**2 / np.maximum(1, nr - 1)
        )
        se = np.sqrt(va + vb)
        use = (n >= 3) & (nr >= 3)
    out = use & np.isfinite(eff) & np.isfinite(df) & (se > 1e-10)
    z = np.flatnonzero(out)
    p = 2 * stats.t.sf(np.abs(eff[z] / se[z]), df[z])
    delta = stats.t.ppf(0.975, df[z]) * se[z]
    q = stats.false_discovery_control(p) if len(p) else p
    return np.column_stack((z, eff[z], eff[z] - delta, eff[z] + delta, p, q))


def validgroups(s, field, a, b):
    # With complete donor links, remove unbalanced repeats or pair when wholly matched.
    one = [j for j, r in enumerate(s) if r[field] == a]
    two = [j for j, r in enumerate(s) if r[field] == b]
    if min(len(one), len(two)) < 3:
        raise ValueError("A group needs three or more observed columns.")
    d1 = [s[j].get("donor") for j in one]
    d2 = [s[j].get("donor") for j in two]
    keys = [x for x in d1 + d2 if x]
    pair = bool(all(d1 + d2) and set(d1) == set(d2) and len(set(d1)) == len(d1) == len(d2))
    if pair:
        two = [two[d2.index(x)] for x in d1]
    elif len(keys) != len(set(keys)):
        raise ValueError("Repeated donor codes require a matched design.")
    return one, two, pair
