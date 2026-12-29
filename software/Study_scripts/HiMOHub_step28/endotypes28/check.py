"""Verify the released reconstruction coefficients independently and audit source overlap."""

from tree import *
from scipy.spatial.distance import cdist


def read(key):
    return pd.read_table(P / ("Gradient28_" + key + ".tsv"))


x, s, g, m = pd.read_pickle(Q / "data.pkl")
xx = x[x.donors]
assert xx.n.sum() == 1521 and len(xx) == 17 and xx.diagnosis.nunique() == 11
assert set(xx.diagnosis).isdisjoint(set(x.loc[~x.held, "diagnosis"]))
old = set(pd.read_table(R / "HiMOHub_step21/expression/public/Tissue_sources.tsv").source)
sel = read("tree").query("decision=='Retained'")
assert len(sel) == 23
models = read("models")
branches = list(models.columns[3:-1])
withheld = read("withheld")
for project, group in withheld.groupby("project"):
    for omitted, u in group.groupby("omitted"):
        ytab = s[project]
        sig = sel.loc[sel.program.eq(omitted), "signature"].iloc[0]
        target = ytab[sig].values
        columns = []
        for b in branches:
            cols = sel.loc[sel.branch.eq(b) & sel.signature.ne(sig), "signature"]
            assert sig not in set(cols) and not set(tx.U[sig]).intersection(
                set(sum([tx.U[k] for k in cols], []))
            )
            y = ytab[cols].dropna(axis=1).values
            assert y.shape[1] >= 2
            columns.append(st.zscore(y.mean(1)))
        X = np.column_stack(columns)
        params = models[models.omitted == omitted]
        for entry in u.itertuples():
            kind = entry.model
            k = {"Continuous": 0, "First PC": -1, "Same branch": -2}.get(kind)
            if k is None:
                k = int(kind[0])
            p = params[params.groups == k]
            B = p[branches].values
            if k > 0:
                ind = cdist(X, B).argmin(1)
                Y = p.prediction.values[ind]
            else:
                Y = (X @ B.T)[:, 0]
            assert np.isclose(entry.r2, 1 - np.mean((target - Y) ** 2), atol=1e-8)
print("Verified prediction coefficients for", len(withheld), "program-model-source combinations")
t = withheld.merge(
    x[["project", "source", "site"]], on="project", validate="m:1", suffixes=["", "_src"]
)
t["stratum"] = np.where(t.source.isin(old), "Earlier tissue set", "Additional sources")
r = []
for (split, scope), v in t.groupby(["split", "stratum"]):
    a = v.groupby(["project", "diagnosis", "n", "model"]).r2.mean().unstack().reset_index()
    means0 = a.groupby("diagnosis").mean(numeric_only=True)
    for k in ["6 groups", "First PC", "Same branch"]:
        r.append(
            [
                split,
                scope,
                len(a),
                a.n.sum(),
                k,
                means0.Continuous.mean(),
                means0[k].mean(),
                *tests(means0.Continuous - means0[k]),
            ]
        )
z = pd.DataFrame(
    r, columns="split scope sources n comparator axes compared diagnoses difference lo hi p".split()
)
z["q"] = bh(z.p)
out(z, "overlap")
print(z.round(4).to_string(index=False))
assert not set(read("lineages").project).intersection(x.project)
print("No direct bulk and matched single-cell project match")
