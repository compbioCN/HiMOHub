"""Fully intersected tissue pairs, donor summaries and dependent correlation tests."""

from pathlib import Path
import sys
import pandas as pd, numpy as np
from scipy import stats

D = Path(__file__).resolve().parent
W = D.parent
Q = D / "private"
O = D / "public"
RNG = np.random.default_rng(260071)
B = 20000
markers = ["VCAM1", "ICAM1", "SELE", "SELP"]
axes = [
    "CA4–IgG",
    "Venous–IgG",
    "CA4–IL1B",
    "Venous–IL1B",
    "IgG difference",
    "IL1B difference",
    "Interaction",
]


def write(k, v, by):
    x = pd.DataFrame(v)
    x["q"] = x[x.p.notna()].groupby(by).p.transform(lambda a: stats.false_discovery_control(a))
    x.to_csv(O / ("Select26_" + k + ".tsv"), index=False, sep="\t", float_format="%.10g")
    return x


def setup():
    sys.path.insert(0, str(W / "states24"))
    from states24.test import pseudobulk

    x, m, d = pseudobulk("282122")
    meta, a, b = pd.read_pickle(W / "core25/private/cells.pkl")["282122"]
    assert d.equals(meta[d.columns])
    assert x.cells.sum() == pd.read_table(W / "states24/public/State24_catalog.tsv").cells.sum()
    assert (
        len(np.load(W.parent / "reference_atlas/release/analysis_rows.npy", mmap_mode="r"))
        == 23031807
    )
    v, p = pd.read_pickle(W / "core24/private/link.pkl")
    alt = pd.read_pickle(W / "cells23/private/scores282122.pkl")[1]["Parent"]
    for end, data in [("", a), ("_end", b)]:
        tmp = p[["donor", "site"]].assign(heavy=alt["IgG dominant"].loc[p["key" + end]].values)
        data["Heavy"] = d.merge(tmp, on=["donor", "site"], how="left", validate="1:1").heavy
    x = x.copy()
    n = x.pivot_table(index="visit", columns="cluster", values="cells", fill_value=0)
    ec = {
        "CA4": ["Endothelial.02"],
        "Venous": ["Endothelial.04", "Endothelial.09", "Endothelial.20"],
        "SELP": ["Endothelial.09"],
    }
    genes = markers + [
        "CXCL12",
        "CCL2",
        "IL6",
        "CXCL8",
        "CXCL16",
        "IL1R1",
        "ACKR1",
        "CXCL9",
        "CXCL10",
        "STAT1",
    ]
    z = pd.DataFrame(index=n.index)
    for k, cl in ec.items():
        r = x[x.cluster.isin(cl)].groupby("visit")[["cells", "depth"] + genes].sum()
        depth = r.depth.where(r.cells >= 20)
        e = np.log2(1 + r[genes].div(depth, axis=0) * 1e6)
        z = z.join(e.add_prefix(k + " | "))
        z[k + " depth"] = r.depth
        z[k + " count"] = r.cells
    pop = {"Plasma": ["03", "08", "09", "10"], "MonoMac": ["09", "04", "05", "03"]}
    for l, vals in pop.items():
        den = n[n.columns[n.columns.str.startswith(l + ".")]].sum(1)
        for j in vals:
            z[l + "." + j] = 100 * n[l + "." + j] / den.where(den >= 20)
        z[l + " count"] = den
    z["IGHG2 group"] = z["Plasma.03"] + z["Plasma.10"]
    z["IGHG3 group"] = z["Plasma.08"] + z["Plasma.09"]
    for suf, h in [("", a), ("_end", b)]:
        t = z.loc[d["visit" + suf]].set_axis(d.index)
        for var in t:
            if var not in h:
                h[var] = t[var]
        for k in ec:
            np.testing.assert_allclose(
                h[k + " | Adhesion"], h[[k + " | " + g for g in markers]].mean(1), equal_nan=True
            )
        np.testing.assert_allclose(h.IgG, h["IGHG2 group"] + h["IGHG3 group"], equal_nan=True)
        np.testing.assert_allclose(h.IL1B, h["MonoMac.09"], equal_nan=True)
    idx = (b - a)[["CA4 | Adhesion", "Venous | Adhesion", "IgG", "IL1B"]].dropna().index
    assert len(idx) == 48 and d.loc[idx].donor.nunique() == 30
    d = d.loc[idx]
    a = a.loc[idx]
    b = b.loc[idx]
    u = a.groupby(d.donor).mean()
    v = b.groupby(d.donor).mean()
    pd.to_pickle((d, a, b, u, v), Q / "paired.pkl")
    return d, a, b, u, v


def samples(n, b=B):
    return np.r_[np.arange(n)[None, :], RNG.integers(n, size=(b, n))]


def residual(X, Z):
    z = Z - Z.mean(1, keepdims=True)
    return X - z @ (
        np.linalg.pinv(z.transpose(0, 2, 1) @ z, hermitian=True) @ (z.transpose(0, 2, 1) @ X)
    )


def norm(X):
    s = X - X.mean(1, keepdims=True)
    v = np.sqrt(np.sum(s * s, 1, keepdims=True))
    return np.divide(s, v, out=np.full_like(s, np.nan), where=v > 1e-10)


def calc(X, I, Z=None, rank=False):
    x = X[I]
    if rank:
        x = stats.rankdata(x, axis=1)
    if Z is not None:
        x = residual(x, Z[I])
    s = norm(x)
    t = s[:, :, 2:].transpose(0, 2, 1) @ s[:, :, :2]
    a, b, c, d = t.reshape(len(I), -1).T
    return np.stack([a, b, c, d, a - b, d - c, a - b + d - c], 1)


def results(mat, keys):
    out = []
    for k, est, z in zip(keys, mat[0], mat[1:].T):
        z = z[np.isfinite(z)]
        if len(z) < 0.95 * (len(mat) - 1):
            continue
        lo, hi = np.quantile(z, [0.025, 0.975])
        p = min(1, 2 * (1 + min((z <= 0).sum(), (z >= 0).sum())) / (len(z) + 1))
        out.append(dict(term=k, beta=est, lo=lo, hi=hi, p=p))
    return out


def run():
    d, a, b, u, v = setup()
    out = []
    roles = ["Adhesion", "Arrest", "Rolling", "Junctions", "CXCL9/10", *markers]
    base = ["CA4 | Adhesion", "Venous | Adhesion", "IgG", "IL1B"]
    for model, tgt, ven in [
        ("Paired", "IgG", "Venous"),
        ("Adjusted", "IgG", "Venous"),
        ("Rank", "IgG", "Venous"),
        ("Heavy chain", "Heavy", "Venous"),
        ("SELP subset", "IgG", "SELP"),
        ("Depth", "IgG", "Venous"),
    ]:
        c = ["CA4 | Adhesion", ven + " | Adhesion", tgt, "IL1B"]
        i = (b - a).dropna(subset=c).index
        h = d.loc[i].donor
        s = a.loc[i].groupby(h).mean()
        t = b.loc[i].groupby(h).mean()
        si = samples(len(t))
        for prog in roles if model == "Paired" else ["Adhesion", "Arrest", "Rolling"]:
            cols = ["CA4 | " + prog, ven + " | " + prog, tgt, "IL1B"]
            X = (t - s)[cols].values
            Z = None
            if model == "Adjusted":
                Z = s[cols].values
            if model == "Depth":
                depth = ["CA4 depth", "Venous depth", "Plasma count", "MonoMac count"]
                Z = (np.log2(b[depth]) - np.log2(a[depth])).groupby(d.donor).mean().values
            mat = calc(X, si, Z, model == "Rank")
            for row in results(mat, axes):
                term = row["term"]
                fam = (
                    "Main" if prog == "Adhesion" else "Genes" if prog in markers else "Secondary"
                ) + (" associations" if term in axes[:4] else " differences")
                out.append(
                    dict(
                        study="GSE282122",
                        model=model,
                        program=prog,
                        family=fam,
                        people=len(t),
                        sites=len(i),
                        **row,
                    )
                )
    q = write("paired", out, ["model", "family"])
    print(
        q[(q.program == "Adhesion") & ((q.model == "Paired") | q.term.isin(axes[-3:]))]
        .drop(columns=["study", "family", "program"])
        .round(4)
        .to_string(index=False),
        flush=True,
    )
    print(
        q[(q.model == "Paired") & q.term.isin(axes[-3:])]
        .pivot(index="program", columns="term", values=["beta", "p"])
        .round(4)
        .to_string()
    )


if __name__ == "__main__":
    run()
