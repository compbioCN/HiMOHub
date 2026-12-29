"""Construct two non-overlapping scores from the independently recurrent families."""

from pathlib import Path
import numpy as np, pandas as pd, os
from scipy import stats as st

root = Path(__file__).resolve().parents[2]
os.chdir(Path(__file__).resolve().parent)
A = root / "program_catalog"
V = A / "phenotype"
f = pd.read_table(A / "atlas13/names.tsv").set_index("signature")
ifn, s100 = f.loc[["PF004", "PF011"], "genes"].str.split("|", regex=False)
g = {
    "IFN": [u for u in ifn if u not in s100],
    "S100": [u for u in s100 if u not in ifn and u != "UTY"],
}


def load(s):
    a = np.load(V / (s + "_scores.npz"))
    return pd.read_table(
        V / (s + "_meta.tsv"), dtype={"dx": str, "disease_id": str, "idx": str}
    ), pd.DataFrame(a["arr"].astype(float), columns=a["genes"])


def z(a):
    a = np.asarray(a)
    return (a - a.mean(0)) / np.maximum(a.std(0, ddof=1), 1e-6)


def res(A, y):
    return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]


def corr(a, b, n):
    x = np.corrcoef(a, b)[0, 1]
    stat = x * np.sqrt(n / (1 - x**2))
    return dict(r=x, p=2 * st.t.sf(abs(stat), n), df=n)


def mat(D, s):
    return np.column_stack([np.ones(len(D)), D[s]]).astype(float)


def tab(s, t):
    d = pd.DataFrame(t)
    d.to_csv(s + ".tsv", sep="\t", index=False, float_format="%.10g")
    return d


def bh(d, col="p", q="q"):
    d[q] = st.false_discovery_control(np.asarray(d[col]))
    return d


def combine(d):
    ws = d.df.values - 1
    v = np.arctanh(d.r.values)
    m = np.average(v, weights=ws)
    h = 1.96 / ws.sum() ** 0.5
    return dict(
        avg_r=np.tanh(m),
        lo=np.tanh(m - h),
        hi=np.tanh(m + h),
        p=2 * st.norm.sf(abs(m) * np.sqrt(ws.sum())),
        p_het=st.chi2.sf(np.sum(ws * (v - m) ** 2), len(d) - 1),
        conj=(max(d.p) if d.r.min() * d.r.max() > 0 else 1.0),
    )
