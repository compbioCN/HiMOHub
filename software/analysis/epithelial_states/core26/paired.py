"""Reconstruct matched changes and compare the endothelial and immune programs."""

from pathlib import Path
import pandas as pd, numpy as np, scipy.stats as st
import statsmodels.api as sm
from vascular import *
from clinical22.measure import tag, visits, dx, pair, scope

D = Path(__file__).resolve().parent
W = D.parent
Q = D / "private"
O = D / "public"


def save(t, k, by=None):
    t = pd.DataFrame(t)
    if "p" in t:
        assert t.p.notna().all(), t[t.p.isna()].head()
        t["q"] = (
            t.groupby(by).p.transform(st.false_discovery_control)
            if by
            else st.false_discovery_control(t.p)
        )
    t.to_csv(O / ("Axis26_" + k + ".tsv"), index=False, sep="\t", float_format="%.10g")
    return t


def summary(a):
    a = pd.Series(a).dropna()
    r = st.ttest_1samp(a, 0)
    l, h = r.confidence_interval()
    return dict(beta=a.mean(), lo=l, hi=h, p=r.pvalue)


def fisher(a):
    z = np.arctanh(np.clip(a, -0.999999, 0.999999))
    t = summary(z)
    return {k: np.tanh(v) if k != "p" else v for k, v in t.items()}


def corr(x, y, control=None):
    a = x.to_numpy()
    b = y.to_numpy()
    n = len(a)
    if control is not None:
        c = sm.add_constant(np.asarray(control), has_constant="add")
        n = n - np.linalg.matrix_rank(c) + 1
        a = a - c @ np.linalg.lstsq(c, a, rcond=None)[0]
        b = b - c @ np.linalg.lstsq(c, b, rcond=None)[0]
    if n < 5 or np.std(a) < 1e-9 or np.std(b) < 1e-9:
        return None
    r = np.clip(np.corrcoef(a, b)[0, 1], -0.999999, 0.999999)
    lo, hi = np.tanh(np.arctanh(r) + np.array([-1, 1]) * 1.959964 / np.sqrt(n - 3))
    return dict(beta=r, lo=lo, hi=hi, p=2 * st.t.sf(abs(r) * np.sqrt((n - 2) / (1 - r * r)), n - 2))


def score(y, base):
    ok = y.loc[base].std(ddof=0).gt(0.05) & y.notna().all()
    z = lambda a: (a - a.loc[base].mean()) / a.loc[base].std(ddof=0)
    s = {}
    genes = {}
    for j, gl in panels.items():
        g = [i for i in gl if ok.get(i, False)]
        if len(g) < max(2, len(gl) / 2):
            continue
        genes[j] = "|".join(g)
        s[j] = z(z(y[g]).mean(axis=1))
    for j, (a, b) in diffs.items():
        if a in s and b in s:
            s[j] = s[a] - s[b]
    for j in ("Junctions", "Adhesion"):
        s[j + " vs EC"] = s[j] - s["Endothelium"]
    s = pd.DataFrame(s)
    assert np.isfinite(s.values).all()
    return s, genes


def prep():
    info = {}
    allv = {}
    arms = {}
    used = []
    prev = pd.read_pickle(W / "core24/private/bulk.pkl")
    for file in ["serial", "other"]:
        expr, meta = pd.read_pickle(Q / (file + ".pkl"))
        for k, v in meta.items():
            if (k, "Active") not in prev:
                continue
            v = v.copy()
            if file == "serial":
                v = v.rename(columns={"week": "visit"})
                v["site"] = "Skin"
                v["drug"] = v.arm
                v.loc[v.arm.ne("Placebo"), "arm"] = "Active"
            v["drug"] = v["drug"].astype(str) if "drug" in v else v.arm
            w = visits.get(k, 16 if dx(k) == "AD" else 12)
            s, g = score(expr[k].loc[v.index], v.visit.eq(0))
            for name, gs in g.items():
                used.append(dict(**tag(k), program=name, genes=gs))
            t = v.join(s)
            allv[k] = t
            for a in ["Active", "Placebo"]:
                if (k, a) not in prev:
                    continue
                x, y = pair(k, t, w, arm=a)
                b, f = [z[s.columns].groupby("who").mean() for z in [x, y]]
                u = f - b
                pd.testing.assert_frame_equal(u[prev[k, a].columns], prev[k, a], check_exact=False)
                arms[k, a] = (b, f, u, x.drug.groupby("who").first())
                info[k, a] = x, y
    pd.to_pickle((arms, info, allv), Q / "paired.pkl")
    save(used, "genes")


if __name__ == "__main__":
    prep()
