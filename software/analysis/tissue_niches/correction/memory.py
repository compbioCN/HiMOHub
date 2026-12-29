from core import *

H = R / "holdout_studies/holdout/data"
d = pd.read_pickle(Q / "gut.pkl")
b = d[d.treatment == "Pre"]
p = d[d.treatment == "Post"]
t = b.merge(p, on=["donor", "site"], validate="1:1").rename(
    columns=dict(f_x="active_base", f_y="active_after", donor="who")
)
print(t.shape)
records = []
fmods = {}
siterecords = []
for name, t in [
    ("GSE100833 W6", pd.read_pickle(H / "segments6.pkl")),
    ("GSE100833 W22", pd.read_pickle(H / "segments22.pkl")),
    ("GSE282122", t),
]:
    t = t.copy()
    t = t[t.who.isin(t.groupby("who").active_base.nunique().loc[lambda s: s == 2].index)]
    v = t.groupby(["who", "active_base"]).active_after.mean().unstack()
    r = v[1] - v[0]
    c = st.ttest_1samp(r, 0)
    ci = c.confidence_interval()
    z = st.wilcoxon(r, zero_method="zsplit")
    rng = np.random.default_rng(19719)
    null = r.to_numpy() @ (2 * rng.integers(2, size=(len(r), 100001)) - 1)
    p = (1 + sum(abs(null) >= abs(r.sum()) - 1e-10)) / 100002.0
    records.append(
        dict(
            study=name,
            n=len(r),
            n_prev=int(t.active_base.sum()),
            n_ref=int((1 - t.active_base).sum()),
            prev=v[1].mean(),
            ref=v[0].mean(),
            higher=sum(r > 0),
            lower=sum(r < 0),
            tie=sum(r == 0),
            beta=r.mean(),
            lo=ci.low,
            hi=ci.high,
            p=p,
        )
    )
    fmods[name] = v
    cov = pd.concat(
        [
            pd.get_dummies(t.who, drop_first=True, prefix="id"),
            pd.get_dummies(t.site, drop_first=True, prefix="site"),
            t.active_base,
        ],
        axis=1,
    ).astype(float)
    X = sm.add_constant(cov)
    assert np.linalg.matrix_rank(X) == X.shape[1]
    fit = sm.OLS(t.active_after, X).fit(
        cov_type="cluster",
        cov_kwds={"groups": t.who, "use_correction": True, "df_correction": True},
        use_t=True,
    )
    l, h = fit.conf_int().loc["active_base"]
    siterecords.append(
        dict(
            study=name,
            n=len(r),
            sites=len(t),
            beta=fit.params.active_base,
            lo=l,
            hi=h,
            p=fit.pvalues.active_base,
        )
    )
pd.to_pickle(fmods, Q / "memory.pkl")
print(save(records, "region_history").round(4).to_string(index=False))
print(save(siterecords, "history_site").round(4))
