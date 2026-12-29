from gut import *

t = pd.read_pickle(Q / "measurements.pkl")[0]
d = t.pivot(index=["who", "site"], columns="week", values="active").dropna()
x = (
    d[d[6] == 0]
    .reset_index()
    .merge(t[t.week == 22][["who", "site", "sequence"]], on=["who", "site"], validate="1:1")
)
x["prior"] = x[0]
x["ileum"] = x.site.eq("Terminal Ileum").astype(float)
x["induction"] = x.sequence.str.startswith("Ust").astype(float)
x["maintenance"] = x.sequence.str.endswith("Ust").astype(float)
v = x.groupby(["who", "prior"])[22].mean().unstack().dropna()
rows = []
for label, cov in [
    ("Unadjusted", []),
    ("Region and arms", ["ileum", "induction", "maintenance"]),
    ("Named segment", ["induction", "maintenance"]),
]:
    X = sm.add_constant(x[["prior"] + cov])
    if label == "Named segment":
        X = pd.concat([X, pd.get_dummies(x.site, drop_first=True, dtype=float)], axis=1)
    assert np.linalg.matrix_rank(X) == X.shape[1]
    m = sm.WLS(x[22] * 100, X, weights=1 / x.groupby("who").prior.transform("size")).fit(
        cov_type="cluster", cov_kwds={"groups": x.who}, use_t=True
    )
    rows.append(
        [
            label,
            x.who.nunique(),
            len(x),
            m.params.prior,
            *m.conf_int().loc["prior"],
            m.pvalues.prior,
        ]
    )
r = tests(100 * (v[1] - v[0]))
rows.append(["Same person", len(v), len(x[x.who.isin(v.index)]), *r[1:]])
g = pd.DataFrame(rows, columns="model people sites beta lo hi p".split())
g["q"] = stats.false_discovery_control(g.p)
print(out(g, "history").round(4))
x.to_pickle(Q / "history.pkl")
