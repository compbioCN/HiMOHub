from pathlib import Path
import pandas as pd, numpy as np, statsmodels.api as sm
from scipy import stats as st

D = Path(__file__).resolve().parent
W = D.parent
genes = ["KSR1", "JAK2", "CXCL9", "CXCL10", "S100A12", "CXCL8"]
raw = pd.read_pickle(D / "data/raw.pkl")
raw.age = raw.age.astype(float)
raw.female = raw.female.astype(float)
d = (
    raw.groupby(["project", "patient", "region", "lineage"])
    .agg({**dict.fromkeys(["dn", "depth"] + genes, "sum"), "age": "first", "female": "first"})
    .reset_index()
)
d = d[(d.dn >= 20) & (d.depth >= 10000)].copy()
u = pd.read_pickle(W / "regulation/input.pkl")
u = u[
    u.p.isin(["0e5c75_ileum", "5e9d99_ileum"]) & u.cluster.isin(["Total", "MonoMac", "Epithelial"])
].copy()
u[genes] = np.rint((2 ** u[genes] - 1).mul(u.depth, axis=0) / 1e6)
u["project"] = u.p.map({"0e5c75_ileum": "IBDverse A", "5e9d99_ileum": "IBDverse B"})
u["region"] = "Ileum"
u["lineage"] = u.cluster
u["patient"] = u.donor
u["age"] = u.age_num
u["female"] = u.sex.eq("female").astype(float)
d = pd.concat([d, u[d.columns]])


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def score(t):
    return z(z(np.log2(1 + 1e6 * t[genes[2:]].div(t.depth, axis=0))).mean(1))


rows = []
points = []
for (study, site), g in d.groupby(["project", "region"]):
    for gene, cell in [("KSR1", "MonoMac"), ("JAK2", "Epithelial")]:
        x = g[g.lineage == cell].set_index("patient")
        t = g[g.lineage == "Total"].set_index("patient")
        v = t.loc[x.index, genes + ["depth"]] - x[genes + ["depth"]]
        assert v.min().min() >= 0
        w = pd.DataFrame(
            dict(
                y=np.log2(1 + 1e6 * x[gene] / x.depth),
                l=score(v),
                age=x.age,
                female=x.female,
                depth=np.log(x.depth),
                fraction=x.dn / t.loc[x.index, "dn"],
            )
        )
        X = z(w)
        X = X.loc[:, X.std() > 1e-8]
        assert not X.isna().any().any()
        m = sm.OLS(X.y, sm.add_constant(X.drop(columns="y"))).fit(cov_type="HC3", use_t=True)
        ci = m.conf_int().loc["l"]
        rows.append(
            dict(
                study=study,
                site=site,
                gene=gene,
                lineage=cell,
                n=len(w),
                beta=m.params.l,
                lo=ci.iloc[0],
                hi=ci.iloc[1],
                p=m.pvalues.l,
            )
        )
        points.append(X.assign(study=study, gene=gene, site=site, lineage=cell))
r = pd.DataFrame(rows)
r["q"] = r.groupby(r.study.str.startswith("IBDverse")).p.transform(st.false_discovery_control)
r.to_csv(D / "public/heldout.tsv", index=False, sep="\t", float_format="%.10g")
print(r.round(5).to_string(index=False))
pd.concat(points).to_pickle(D / "data/heldout.pkl")
