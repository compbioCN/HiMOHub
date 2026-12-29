from test import *


def rd(k):
    return pd.read_table(O / ("State24_" + k + ".tsv"))


u = rd("coverage").query("study==282122").set_index("cluster").drop(columns=["name", "lineage"])
t = rd("trajectories")
f = rd("families")
r = rd("contrasts")
k = cat[["name", "lineage", "profiles", "cell", "nucleus", "markers"]].join(u)
assert len(k) == 258


def lists(y):
    return y.groupby("cluster").score.agg(lambda a: " | ".join(a))


def populate(label, a, scope):
    k[label] = lists(a).reindex(k.index)
    k.loc[k[label].isna() & k.index.isin(scope), label] = "No qualifying signal"
    k[label] = k[label].fillna("Not assessable")


q = t[t.q.lt(0.05)]
ep = t[t.score.eq("Annotation markers") & t.q_equiv.lt(0.05)]
populate("equivalence", ep, t.cluster)
populate("inflammation_decline", q[q.score.isin(infl) & q.beta.lt(0)], t.cluster)
populate("inflammation_rise", q[q.score.isin(infl) & q.beta.gt(0)], t.cluster)
populate("support_gain", q[q.score.isin(sup) & q.beta.gt(0)], t[t.score.isin(sup)].cluster)
populate("family_decline", f[f.q.lt(0.05) & f.beta.lt(0)], f.cluster)
populate("family_rise", f[f.q.lt(0.05) & f.beta.gt(0)], f.cluster)
rr = r[
    (r.reference == "NN") & r.score.isin(infl) & r.endpoint.isin(["Baseline", "Follow-up"])
].copy()
rr["upper_p"] = np.where(rr.beta > 0, rr.p / 2, 1 - rr.p / 2)
rr = rr.pivot(
    index=["cluster", "score", "pairs", "people"], columns="endpoint", values=["upper_p", "beta"]
).dropna()
rr.columns = ["_".join(v) for v in rr.columns]
rr["p"] = rr[["upper_p_Baseline", "upper_p_Follow-up"]].max(1)
rr["q"] = bh(rr.p)
rr = save(rr.reset_index(), "persistence")
populate("residual_inflammation", rr[rr.q.lt(0.05)], rr.cluster)
f0 = pd.read_table(V / "programs/public/Family_summary.tsv")[["name", "short", "theme"]].set_index(
    "short"
)
f0["eligible_clusters"] = f.groupby("score").size().reindex(f0.index, fill_value=0)
f0["decreases"] = (
    f[f.q.lt(0.05) & f.beta.lt(0)].groupby("score").size().reindex(f0.index, fill_value=0)
)
f0["increases"] = (
    f[f.q.lt(0.05) & f.beta.gt(0)].groupby("score").size().reindex(f0.index, fill_value=0)
)
save(f0.reset_index(), "programs")
print("Persistence tests", len(rr), rr.nsmallest(5, "q").round(3).to_string(index=False))
print(
    k.loc[
        k.status.eq("Eligible"),
        ["equivalence", "inflammation_decline", "support_gain", "residual_inflammation"],
    ].to_string()
)
print(f0[f0.decreases > 1])
# Relative composition within the parent lineage requires adequate total lineage cells and observed cluster members.
x, m, ps = pseudobulk("282122")
y = x.pivot(index="visit", columns="cluster", values="cells").fillna(0)
parent = y.T.groupby(cat.lineage).sum().T
rows = []
for a in y:
    if k.loc[a, "status"] != "Eligible":
        continue
    denom = parent.loc[:, cat.loc[a, "lineage"]]
    score = 100 * y[a] / denom.where(denom >= 20)
    pa = ps[ps.visit.map(score).notna() & ps.visit_end.map(score).notna()]
    a0 = pa[pa.history == "IN"]
    if a0.donor.nunique() < 6:
        continue
    pre = a0.visit.map(score).groupby(a0.donor).mean()
    post = a0.visit_end.map(score).groupby(a0.donor).mean()
    rows.append(
        [a, "Change", len(a0), a0.donor.nunique(), pre.mean(), post.mean(), *paired(post - pre)]
    )
    if pa[pa.history == "NN"].donor.nunique() < 6:
        continue
    i = pa[pa.history.isin(["IN", "NN"])]
    for target, vis in [("Initial", "visit"), ("Follow-up", "visit_end")]:
        rows.append(
            [a, target, len(i), i.donor.nunique(), np.nan, np.nan, *adjusted(i, i[vis].map(score))]
        )
c = pd.DataFrame(rows, columns="cluster endpoint pairs people before after beta lo hi p".split())
c["q"] = c.groupby("endpoint").p.transform(bh)
save(c, "composition")
print("Composition\n", c[c.q < 0.05].round(4).to_string(index=False))
subset = c[c.endpoint.eq("Follow-up")].set_index("cluster")
k["residual_fraction"] = np.select(
    [
        k.index.isin(subset[subset.q.lt(0.05) & subset.beta.gt(0)].index),
        k.index.isin(subset[subset.q.lt(0.05) & subset.beta.lt(0)].index),
        k.index.isin(subset.index),
    ],
    ["Higher", "Lower", "Unresolved"],
    "Not assessable",
)
ex = rd("coverage")
for code, z in ex[ex.study.ne(282122)].groupby("study"):
    k["GSE" + str(code)] = z.set_index("cluster").status
save(
    k.reset_index().rename(columns={"cell": "cell_profiles", "nucleus": "nuclear_profiles"}),
    "catalog",
)
# Compare pairs of scores in identical segments.
d = pd.read_pickle(Q / "delta.pkl")
comparisons = {
    "T": [("Residency", "Type 17")],
    "MonoMac": [("Complement", "CXCL9/10")],
    "Endothelial": [("Vascular junctions", "CXCL9/10"), ("Vascular junctions", "Adhesion")],
    "Epithelial": [("Epithelial junctions", "Barrier stress")],
    "Fibroblast": [("Niche support", "Inflammatory mediators")],
}
g = []
for (code, a), s in d.items():
    if code != "282122":
        continue
    for l, h in comparisons.get(cat.loc[a, "lineage"], []):
        if ("Target", l) in s and ("Target", h) in s:
            v = s["Target"]
            g.append([a, l, h, len(v), v[l].mean(), v[h].mean(), *paired(v[l] - v[h])])
g = pd.DataFrame(
    g, columns="cluster first second people change_first change_second beta lo hi p".split()
)
g["q"] = bh(g.p)
save(g, "divergence")
print(g.round(4).to_string(index=False))
