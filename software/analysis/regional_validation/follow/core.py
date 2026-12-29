import pandas as pd, numpy as np
from pathlib import Path
import scipy.stats as st, statsmodels.api as sm
from scipy.special import expit

D = Path(__file__).resolve().parent
R = D.parents[1]
Q = D / "private"
P = D / "public"
S = R / "source_registry/tables"
panels = {
    x.panel: x.genes.split(", ")
    for x in pd.read_table(R / "clinical_validation/clinical/public/Markers.tsv").itertuples()
    if x.panel in ("Local", "S100", "Early", "Tcell")
}
panels["Keratin"] = ["KRT6A", "KRT6B", "KRT16", "KRT17"]
assert len(set(sum(panels.values(), []))) == sum(len(x) for x in panels.values())


def save(df, name):
    df = pd.DataFrame(df)
    if "p" in df:
        df["q"] = st.false_discovery_control(df.p)
    df.to_csv(P / (name + ".tsv"), sep="\t", index=False, float_format="%.9g")
    return df


def z(t):
    return (t - t.mean()) / t.std(ddof=0)


def reg(t, x, y, cov, zscore=False):
    c = sm.add_constant(t[[x, *cov]], has_constant="add").astype(float)
    c = c.loc[:, (c.columns == "const") | (c.std() > 1e-8)]
    assert np.linalg.matrix_rank(c.values) == len(c.columns)
    if zscore:
        c[x] = z(c[x])
    fit = sm.OLS(z(t[y]) if zscore else t[y], c).fit(cov_type="HC3", use_t=True)
    l, h = fit.conf_int().loc[x]
    return dict(n=len(c), beta=fit.params[x], lo=l, hi=h, se=fit.bse[x], p=fit.pvalues[x])


def scores(y, b, panels=panels):
    m = pd.DataFrame(index=y.index)
    for k, g in panels.items():
        use = [t for t in g if t in y and y.loc[b, t].std() > 0]
        assert len(use) >= 0.5 * len(g), (k, use)
        if k == "Local":
            assert len(use) == 4
        x = y[use]
        x0 = x.loc[b]
        a = ((x - x0.mean()) / x0.std(ddof=0)).mean(1)
        m[k] = (a - a.loc[b].mean()) / a.loc[b].std(ddof=0)
    a = m[["S100", "Early", "Tcell"]].mean(1)
    m["Joint"] = (a - a.loc[b].mean()) / a.loc[b].std(ddof=0)
    return m
