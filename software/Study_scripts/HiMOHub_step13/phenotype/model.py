"""Lineage-restricted donor coordinates and frozen projection into other blood cohorts."""

from pathlib import Path
from collections import Counter
import numpy as np, pandas as pd
from scipy import stats
from sklearn.mixture import GaussianMixture


def tab(z, path):
    z = pd.DataFrame(z)
    z.to_csv(path + ".tsv", index=False, sep="\t", float_format="%.9g")
    return z


def adjust(z):
    z = pd.DataFrame(z)
    z["q"] = stats.false_discovery_control(z.p.to_numpy())
    return z


def residual(X, Y):
    return Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]


def zscore(A):
    return (A - A.mean(0)) / np.maximum(A.std(0, ddof=1), 1e-8)


def rtest(U, V, df):
    r = np.corrcoef(U, V)[0, 1]
    return dict(r=r, df=df, p=2 * stats.t.sf(abs(r) * np.sqrt(df / max(1e-10, 1 - r**2)), df))


def npz(stem):
    a = np.load(stem + "_scores.npz")
    return pd.read_table(stem + "_meta.tsv", dtype={"dx": str, "disease_id": str}), pd.DataFrame(
        a["arr"].astype(float), columns=a["genes"]
    )


F = pd.read_table("../atlas13/names.tsv")
gs = {r.signature: r.genes.split("|") for r in F.itertuples()}
short = F.set_index("signature").short.to_dict()
items = [
    ("MonoMac", 4),
    ("T", 4),
    ("MonoMac", 1),
    ("T", 1),
    ("MonoMac", 11),
    ("MonoMac", 16),
    ("T", 6),
    ("T", 9),
]
items = [(line, f"PF{i:03}") for line, i in items]
count = Counter(g for f in sorted(set(t for l, t in items)) for g in gs[f])
G = {
    f: [g for g in gs[f] if count[g] == 1 or g == gs[f][0]]
    for f in sorted(set(t for l, t in items))
}
LAB = ["MNP" if l == "MonoMac" else l for l, f in items]
labels = [l + " · " + short[f] for l, (_, f) in zip(LAB, items)]
axes = ["PC1", "PC2", "PC3"]


def score(W, f, part):
    genes = G[f] if part == 0 else G[f][part - 1 :: 2]
    V = W[genes]
    if V.notna().all().mean() < 0.6:
        return None
    return V.mean(1).to_numpy()
