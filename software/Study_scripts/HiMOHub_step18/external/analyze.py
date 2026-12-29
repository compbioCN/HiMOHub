from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
from scipy import stats as st

D = Path(__file__).resolve().parent
t = pd.read_pickle(D / "data/raw.pkl")
local = ["CXCL9", "CXCL10", "S100A12", "CXCL8"]
genes = local + ["KSR1", "JAK2", "C1QA", "S100A8", "S100A9", "VCAN", "FCN1"]
t.age = t.age.astype(float)
t.female = t.female.astype(float)
assert t.groupby(["project", "patient"]).age.nunique().max() == 1
d = (
    t.groupby(["project", "patient", "region", "lineage"])
    .agg(
        {
            **dict.fromkeys(["dn", "depth"] + genes, "sum"),
            "age": "first",
            "female": "first",
            "gsm": "nunique",
        }
    )
    .reset_index()
)
d = d[(d.dn >= 20) & (d.depth >= 10000)].copy()
d[genes] = np.log2(1 + 1e6 * d[genes].div(d.depth, axis=0))


def z(y):
    return (y - y.mean()) / y.std(ddof=0)


def save(a, name):
    a.to_csv(D / "public" / f"{name}.tsv", index=False, sep="\t", float_format="%.10g")


rows = []
allpoints = []
for (study, region), w in d.groupby(["project", "region"]):
    v = w[w.lineage == "Total"].set_index("patient")
    for gene, cell in [("KSR1", "MonoMac"), ("JAK2", "Epithelial")]:
        for pop in ["MonoMac", "Epithelial"]:
            g = w[w.lineage == pop].set_index("patient")
            y = pd.DataFrame(
                dict(
                    y=g[gene],
                    l=z(z(v[local]).mean(axis=1)),
                    age=g.age,
                    female=g.female,
                    depth=np.log(g.depth),
                    fraction=g.dn / v.dn,
                )
            ).loc[g.index]
            assert y[["l", "y"]].notna().all().all()
            h = (
                z(y)
                .fillna(0)
                .assign(
                    study=study,
                    site=region,
                    gene=gene,
                    lineage=pop,
                    primary=cell == pop,
                    detected=g[gene].gt(0),
                    cells=g.dn,
                )
            )
            allpoints.append(h)
data = pd.concat(allpoints)
data.to_pickle(D / "data/points.pkl")
for (gene, region, lineage), w in data.groupby(["gene", "site", "lineage"]):
    for study, g in list(w.groupby("study")) + [("Pooled", w)]:
        k = g[["l", "age", "female", "depth", "fraction"]].copy()
        if study == "Pooled":
            k["cohort"] = (g.study == "GSE282122") * 1.0
        k = sm.add_constant(k.loc[:, k.std() > 1e-8])
        assert np.linalg.matrix_rank(k) == k.shape[1]
        m = sm.OLS(g.y, k).fit(cov_type="HC3", use_t=True)
        lo, hi = m.conf_int().loc["l"]
        rows.append(
            dict(
                study=study,
                site=region,
                gene=gene,
                lineage=lineage,
                primary=g.primary.iloc[0],
                n=len(g),
                cells=g.cells.sum(),
                detected=g.detected.sum(),
                beta=m.params.l,
                lo=lo,
                hi=hi,
                p=m.pvalues.l,
                df=m.df_resid,
                age="age" in k,
                sex="female" in k,
            )
        )
out = pd.DataFrame(rows)
out["q"] = out.groupby([out.study.eq("Pooled"), out.primary]).p.transform(
    st.false_discovery_control
)
save(out, "external")
print(out[out.primary].round(4).to_string(index=False))
print(out[(~out.primary) & out.study.eq("Pooled")].round(4).to_string(index=False))
