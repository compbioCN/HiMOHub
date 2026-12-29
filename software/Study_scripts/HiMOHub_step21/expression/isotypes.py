"""Evaluate IgG vs IgA at pretreatment, with independent histology in IBDome."""

from matrix import *
import statsmodels.api as sm
import scipy.stats as st

U = D.parent / "phenotype/private"
G = "IGHG1 IGHG2 IGHG3 IGHG4".split()
A = ["IGHA1", "IGHA2"]


def ratio(a):
    assert a[G + A].notna().all().all() and (a[G + A] >= 0).all().all()
    return np.log2(1 + a[G].sum(axis=1)) - np.log2(1 + a[A].sum(axis=1))


x = pd.read_pickle(Q / "linear.pkl")
p = x[(x.lineage == "Plasma") & (x.treatment == "Pre") & (x.arm == "case")].copy()
for k in ("IgG", "IgA"):
    p[k] = p.cells * p.name.str.contains(k + " plasma")
b = (
    p.groupby(["unit", "donor", "inflammation", "site"])[G + A + ["cells", "IgG", "IgA"]]
    .sum()
    .reset_index()
)
b = b[b.cells >= 20].copy()
b["Plasma log ratio"] = ratio(b[G + A].div(b.cells, axis=0))
for k in ("IgG", "IgA"):
    b[k + " plasma fraction"] = 100 * b[k] / b.cells
u = pd.read_pickle(W / "follow/private/gut.pkl")
v = pd.read_pickle(U / "UMI.pkl")
assert v.index.equals(u.index)
u["All cells log ratio"] = ratio(2 ** v[G + A] - 1)
u = u.query('treatment=="Pre"').copy()
rows = []
for scope in ["All segments", "Colon and rectum"]:
    for measure in (
        "Plasma log ratio",
        "IgG plasma fraction",
        "IgA plasma fraction",
        "All cells log ratio",
    ):
        d = b if measure in b else u
        if scope != "All segments":
            d = d[d.site != "Terminal_Ileum"]
        w = d.groupby(["donor", "inflammation"])[measure].mean().unstack().dropna()
        delta = w.Inflamed - w.Non_Inflamed
        t = st.ttest_1samp(delta, 0)
        lo, hi = t.confidence_interval()
        rows.append(
            dict(
                cohort="GSE282122",
                scope=scope,
                contrast=measure,
                n=len(delta),
                inflamed=w.Inflamed.mean(),
                other=w.Non_Inflamed.mean(),
                beta=delta.mean(),
                lo=lo,
                hi=hi,
                p=t.pvalue,
            )
        )
r = pd.DataFrame(rows)
r["q"] = st.false_discovery_control(r.p)
out(r, "Origin_isotype")
print(r.round(5).to_string(index=False))

m, v = pd.read_pickle(U / "IBD.pkl")
assert m.index.equals(v.index)
m["ratio"] = ratio(2 ** v[G + A] - 1)
m["total"] = np.log2(1 + (2 ** v[G + A] - 1).sum(axis=1))
m["injury"] = 100 * m.injury
df = pd.read_pickle(U / "gut_scores.pkl")
assert df.sample_id.equals(m.sample_id)
m = m.join(df[["Intensity", "Balance"]])
rows = []
for scope in ("All", "Same visit"):
    for model, extra in [
        ("Ratio", []),
        ("Total", ["total"]),
        ("Total and inflammation", ["total", "Intensity", "Balance"]),
    ]:
        d = m.copy()
        adj = ["age", "female", "uc", "Berlin", "ileal", "resected"]
        if scope == "Same visit":
            d = d[d.groupby("visit_key").pid.transform("size") > 1].copy()
            adj = [k for k in adj if d.groupby("visit_key")[k].nunique().max() > 1]
            keep = ["injury", "ratio"] + adj + extra
            d[keep] = d[keep].astype(float) - d.groupby("visit_key")[keep].transform("mean")
        X = sm.add_constant(d[["ratio"] + adj + extra].astype(float))
        assert np.linalg.matrix_rank(X) == X.shape[1]
        f = sm.WLS(d.injury, X, weights=1 / d.groupby("pid").pid.transform("size")).fit(
            cov_type="cluster", cov_kwds={"groups": d.pid}, use_t=True
        )
        lo, hi = f.conf_int().loc["ratio"]
        rows.append(
            dict(
                cohort="IBDome",
                scope=scope,
                model=model,
                people=d.pid.nunique(),
                visits=d.visit_key.nunique(),
                n=len(d),
                beta=f.params.ratio,
                lo=lo,
                hi=hi,
                p=f.pvalues.ratio,
            )
        )
r = pd.DataFrame(rows)
r["q"] = st.false_discovery_control(r.p)
out(r, "Origin_isotype_histology")
print(r.round(5).to_string(index=False))
