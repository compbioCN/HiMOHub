from core import *

H = R / "holdout_studies/holdout/data"
d = pd.read_pickle(Q / "gut.pkl")
b = d[d.treatment == "Pre"]
p = d[d.treatment == "Post"]
t = b.merge(p, on=["donor", "site"], validate="1:1").rename(
    columns=dict(f_x="active_base", f_y="active_after", donor="who")
)
t = t.rename(columns={q + "_x": q + "_base" for q in ["Local", "S100", "Early", "Tcell"]})
results = []
for name, t in [
    ("GSE100833 W6", pd.read_pickle(H / "segments6.pkl")),
    ("GSE100833 W22", pd.read_pickle(H / "segments22.pkl")),
    ("GSE282122", t),
]:
    t = t.copy()
    t = t[t.who.isin(t.groupby("who").active_base.size().loc[lambda s: s >= 2].index)]
    for pred in ["Local_base", "S100_base", "Early_base", "Tcell_base"]:
        for adj in [False, True]:
            cov = pd.concat(
                [
                    pd.get_dummies(t.who, drop_first=True, prefix="id"),
                    pd.get_dummies(t.site, drop_first=True, prefix="site"),
                    t[[pred] + (["active_base"] if adj else [])],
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
            l, h = fit.conf_int().loc[pred]
            results.append(
                dict(
                    study=name,
                    predictor=pred,
                    control=adj,
                    n=t.who.nunique(),
                    sites=len(t),
                    beta=fit.params[pred],
                    lo=l,
                    hi=h,
                    p=fit.pvalues[pred],
                )
            )
print(save(results, "segment_RNA").round(4).to_string(index=False))
