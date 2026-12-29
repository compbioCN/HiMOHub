from clinical import *
import contextlib
from validate import join
from context import series

# GSE100833 shares IGHG1 and IGHA1 with sequence-based analyses.
from bridge import parts

genes = ["IGHG1", "IGHA1"]


def vals(t, ref):
    v = (t - t[ref].mean()) / t[ref].std(ddof=0)
    h = pd.DataFrame({"Ig contrast": v.IGHG1 - v.IGHA1, "Ig mean": (v.IGHG1 + v.IGHA1) / 2})
    for k, items in subsets.items():
        h[k] = v[items].mean(axis=1)
    return (h - h[ref].mean()) / h[ref].std(ddof=0)


m, x = pd.read_pickle(Q / "IBD.pkl")
a, b = pd.read_pickle(Q / "gene_transfer.pkl")
t1, t2 = pd.read_pickle(Q / "transfer.pkl")
assert a[["site", "week", "who"]].equals(t1[["site", "week", "who"]])
assert b.index.equals(t2.index)
common = set.intersection(
    *(
        set(y.columns[y.std().gt(0)])
        for y in [
            a[t1.week == 0].select_dtypes("number"),
            b[t2.week == 0],
            *[x.loc[t.index] for _, t in m.groupby("dx")],
        ]
    )
)
subsets = {k: sorted(common.intersection(parts[k])) for k in ["Ig chains", "Other members"]}
genes = sorted(set(genes + sum(subsets.values(), [])))
out([dict(part=k, count=len(v), genes="|".join(v)) for k, v in subsets.items()], "Context_members")
ig = {}
for dx, d in m.groupby("dx"):
    ig[dx] = vals(x.loc[d.index, genes], np.ones(len(d), bool))
s = {"IBDome": pd.concat(ig.values()).sort_index()}
for t, y in [(t1, a), (t2, b)]:
    k = t.study.iat[0]
    s[k] = (
        t[["who", "week", "site"]]
        .join(vals(y[genes], t.week == 0))
        .query("week==0")
        .drop(columns="week")
    )
rows = []
for name, timing, t, cov in series():
    if name == "IBDome":
        t = t.join(s[name])
    else:
        t = t.merge(s[name], on=["site", "who"], validate="1:1")
    t = t.copy().reset_index(drop=True)
    assert not t["Ig contrast"].isna().any()
    t.active = 100 * t.active.astype(float)
    site = pd.get_dummies(t.site, dtype=float, drop_first=True, prefix="site")
    t = t.join(site)
    cov = list(site) + cov
    for kk, terms in [
        ("Common", list(subsets) + ["Intensity", "Balance", "IL4I1 / IDO1"]),
        ("Pair", ["Ig contrast", "Ig mean"]),
        ("Adjusted", ["Ig contrast", "Ig mean", "Intensity", "Balance"]),
    ]:
        for stg, v in [
            ("Overall", t),
            ("Within", t[t.groupby("visit").who.transform("size") > 1].copy()),
        ]:
            if stg == "Within":
                cols = ["active"] + terms + cov
                v[cols] = v[cols].astype(float) - v.groupby("visit")[cols].transform("mean")
            keep = []
            for k in cov:
                xx = np.c_[np.ones(len(v)), v[terms + keep]]
                if np.linalg.matrix_rank(np.c_[xx, v[k]]) > xx.shape[1]:
                    keep.append(k)
            for r in fit(
                v,
                "active",
                terms,
                keep,
                cluster="who",
                weights=1 / v.groupby("who").who.transform("size"),
            )[:2]:
                rows.append(dict(study=name, endpoint=timing, level=stg, model=kk, **r))
e = pd.DataFrame(rows)
e["q"] = e.groupby("model").p.transform(st.false_discovery_control)
out(e, "Context_isotype")
print(e.query('model=="Adjusted" and variable=="Ig contrast"').round(4).to_string(index=False))
y = pd.read_pickle(W / "expression/private/genes.pkl")[["IGHG1", "IGHA1"]]
ds = pd.read_pickle(W / "expression/private/scores.pkl")
subsets = {}
X = pd.read_pickle(W / "expression/private/design.pkl")
import statsmodels.api as sm

rows = []
for k, h in ds.groupby("source"):
    if y.loc[h.index].isna().any().any():
        continue
    assert np.array_equal(X[k][:, 1], h.arm == "case")
    iso = vals(y.loc[h.index], h.arm == "case")
    for nm in iso:
        r = sm.OLS(iso[nm].values, X[k]).fit(cov_type="HC3", use_t=True)
        rows.append(
            [
                h.project.iat[0],
                h.disease.iat[0],
                h.site.iat[0],
                nm,
                int((h.arm == "case").sum()),
                int((h.arm != "case").sum()),
                r.params[1],
                *r.conf_int()[1],
                r.pvalues[1],
            ]
        )
e = pd.DataFrame(rows, columns="study dx tissue measure cases reference beta lo hi p".split())
e["q"] = st.false_discovery_control(e.p)
out(e, "Context_tissue")
print(e[e.measure == "Ig contrast"].round(4).to_string(index=False))
