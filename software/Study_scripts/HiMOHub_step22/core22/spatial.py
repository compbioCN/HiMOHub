"""Independent spatial test of microscale co-variation. Only patient/specimen summaries for inference."""

import numpy as np, pandas as pd
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.stats import ttest_1samp, false_discovery_control
import sys

D = Path(__file__).resolve().parent
W = D.parent
V = W.parent / "HiMOHub_step21"
U = D / "public"
Q = D / "private"
sys.path.insert(0, str(V / "neighborhood"))
from features import P

vars = list(P)


def scale(a):
    a = a - a.mean(0)
    return a / np.maximum(1.0e-10, a.std(0))


def out(t, k):
    t.to_csv(U / ("Location_" + k + ".tsv"), sep="\t", index=False, float_format="%.10g")


def build():
    rows = []
    maps = []
    for no, p in enumerate(sorted((V / "niches/private").glob("sp_*.npz"))):
        y = dict(np.load(p))
        org, dx = str(y["organ"]), str(y["dx"])
        cl = y["c"]
        if dx in ["HC", "Ctrl"]:
            continue
        X = y["adj"].astype(float)
        f = y["field"]
        xy = y["xy"]
        # Local cross-cell averages, stratified by field, no cross-field neighbors.
        arr = np.full((len(cl), 24), -1, np.int32)
        for fid in np.unique(f):
            a = np.where(f == fid)[0]
            if len(a) < 25:
                continue
            ii = cKDTree(xy[a]).query(xy[a], k=25)[1]
            keep = ii != np.arange(len(a))[:, None]
            keep[:, -1] = ~np.all(keep[:, :24], axis=1)
            arr[a] = a[ii[keep].reshape(-1, 24)]
        for sender, signal in [(1, "Cytotoxic"), (0, "S100"), (0, "IFN")]:
            for target, prog in [
                (0, ["CXCL", "IFN"]),
                (1, ["Cytotoxic", "IFN"]),
                (2, ["IFN", "Early", "Remodel"]),
                (3, ["IFN", "Homing", "Remodel"]),
            ]:
                if target == sender:
                    continue
                valid = (cl == target) & np.isfinite(X[:, 0]) & (arr[:, 0] >= 0)
                ix = np.flatnonzero(valid)
                if len(ix) < 60:
                    continue
                A = arr[ix]
                mask = (cl[A] == sender) & np.isfinite(X[A, 0])
                ct = mask.sum(1)
                sub = X[A, vars.index(signal)]
                ok = ct > 0
                if ok.sum() < 50:
                    continue
                mean = np.where(mask, sub, 0.0).sum(1)[ok] / ct[ok]
                jj = ix[ok]
                nn = A[ok][mask[ok]]
                if len(np.unique(nn)) < 20:
                    continue
                # Partial out lineage counts and acquisition variables at receiving cells.
                Z = np.c_[
                    y["B"][jj, 1:], np.log1p(ct[ok]), np.log(y["rel"][jj]), np.log(y["depth"][jj])
                ]
                Z = np.c_[
                    np.ones(len(jj)),
                    scale(Z),
                    pd.get_dummies(f[jj], drop_first=True).values.astype(float),
                    pd.get_dummies(y["subtype"][jj], drop_first=True).values.astype(float),
                ]
                a = np.c_[mean, X[jj][:, [vars.index(k) for k in prog]]]
                res = scale(a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0])
                for j, score in enumerate(prog):
                    if min(res[:, 0].std(), res[:, j + 1].std()) < 0.99:
                        continue
                    corr = (res[:, 0] * res[:, j + 1]).mean()
                    rows.append(
                        [
                            no,
                            org,
                            dx,
                            signal,
                            ["Myeloid", "T cells", "Epithelial", "Fibroblast"][target],
                            score,
                            len(jj),
                            len(np.unique(nn)),
                            corr,
                            np.arctanh(corr),
                        ]
                    )
        print(no, org, dx, len(rows), flush=True)
    t = pd.DataFrame(
        rows, columns="index organ diagnosis neighbor lineage center cells contacts r z".split()
    )
    t.to_pickle(Q / "spatial.pkl")


def test():
    t = pd.read_pickle(Q / "spatial.pkl")
    rows = []
    for k, b in t.groupby(["organ", "neighbor", "lineage", "center"]):
        if len(b) < 4:
            continue
        r = ttest_1samp(b.z, 0)
        rows.append(
            [
                *k,
                len(b),
                b.cells.sum(),
                b.contacts.sum(),
                *np.tanh([b.z.mean(), *r.confidence_interval()]),
                r.pvalue,
            ]
        )
    v = pd.DataFrame(
        rows,
        columns="organ neighbor lineage center specimens cells contacts effect lo hi p".split(),
    )
    v["q"] = false_discovery_control(v.p)
    out(v, "programs")
    a = v.pivot(
        index=["neighbor", "lineage", "center"],
        columns="organ",
        values=["effect", "p", "specimens"],
    ).dropna()
    a.columns = ["_".join(s) for s in a.columns]
    a["p"] = np.where(a.effect_Colon * a.effect_Kidney > 0, a[["p_Colon", "p_Kidney"]].max(1), 1.0)
    a["q"] = false_discovery_control(a.p)
    out(a.reset_index(), "shared")
    print(v.sort_values("q").head(12).round(4).to_string(index=False))
    print(a.sort_values("q").head(5).round(4))


if __name__ == "__main__":
    build()
    test()
