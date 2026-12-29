from axes import *
import statsmodels.api as sm

marker = ["Intensity", "Balance"]
joint = PC + marker


def fit(df, y, terms, cov=[], linear=True, cluster=None, weights=None):
    cols = [*terms, *cov]
    u = df.dropna(subset=[y] + cols).copy()
    xx = u[cols].astype(float)
    X = sm.add_constant(xx, has_constant="add")
    assert np.linalg.matrix_rank(X) == X.shape[1], (y, cols)
    if linear:
        if weights is None:
            weights = np.ones(len(u))
        if cluster:
            r = sm.WLS(u[y].astype(float), X, weights=weights).fit(
                cov_type="cluster", cov_kwds=dict(groups=u[cluster]), use_t=True
            )
        else:
            r = sm.OLS(u[y].astype(float), X).fit(cov_type="HC3", use_t=True)
    else:
        r = sm.GLM(u[y].astype(float), X, family=sm.families.Binomial()).fit(cov_type="HC1")
        assert r.converged
    return [
        dict(
            variable=k,
            n=len(u),
            people=u[cluster].nunique() if cluster else None,
            beta=r.params[k],
            lo=r.conf_int().loc[k, 0],
            hi=r.conf_int().loc[k, 1],
            p=r.pvalues[k],
        )
        for k in terms
    ]


def ibd():
    m, y = pd.read_pickle(Q / "IBD.pkl")
    u = []
    for dx, j in m.groupby("dx"):
        v = score(y.loc[j.index])
        print(dx, v[f].notna().all().sum())
        t = transform(v)
        u.append(v.drop(columns=list(t.columns.intersection(v.columns))).join(t))
    a = pd.concat(u).sort_index()
    df = m.join(a, rsuffix="_rna")
    for k in a:
        if k in m:
            df[k] = a[k]
    df.injury *= 100
    df.to_pickle(Q / "gut_scores.pkl")
    base = ["age", "female", "uc", "ileal", "resected", "Berlin"]
    pair = df[df.groupby("visit_key").pid.transform("size") > 1].copy()
    rows = []
    vs = []
    for g, t in [
        ("All", df),
        ("Same visit", pair),
        ("CD", df[df.uc == 0]),
        ("UC", df[df.uc == 1]),
        ("Biopsy", df[df.resected == 0]),
    ]:
        cov = [k for k in base if t[k].nunique() > 1]
        if g == "Same visit":
            t = t.copy()
            cov = (
                ["ileal"]
                if t.groupby("visit_key").resected.nunique().max() == 1
                else ["ileal", "resected"]
            )
            adj = ["injury", *cov, *a.dropna(axis=1).columns]
            t.loc[:, adj] = t[adj].astype(float) - t.groupby("visit_key")[adj].transform("mean")
        w = 1 / t.groupby("pid").pid.transform("size")
        for key, vars in [
            ("Scores", marker),
            ("Programs", PC),
            ("Joint", joint),
            ("Lineages", joint + ["M", "E", "T", "F"]),
        ]:
            for r in fit(t, "injury", vars, cov, cluster="pid", weights=w):
                rows.append(dict(scope=g, model=key, **r))
        if g in ["All", "Same visit"]:
            for k in cat.index:
                if t[k].isna().any():
                    continue
                for mod, adj in [("Clinical", cov), ("Intensity", cov + marker)]:
                    v = fit(t, "injury", [k], adj, cluster="pid", weights=w)[0]
                    vs.append(dict(scope=g, model=mod, **v))
    u = pd.DataFrame(rows)
    u["q"] = u.groupby("model").p.transform(st.false_discovery_control)
    out(u, "Histology")
    print(u[u.model.eq("Joint")].round(4).to_string(index=False))
    v = pd.DataFrame(vs)
    v["q"] = v.groupby("model").p.transform(st.false_discovery_control)
    out(v, "Histology_programs")
    print(
        v.query('q < .05 and model=="Intensity"')
        .sort_values("q")
        .head(14)
        .round(4)
        .to_string(index=False)
    )


def outcomes():
    a = pd.read_pickle(Q / "scores.pkl")
    m = pd.read_pickle(W / "expression/private/clinical.pkl").loc[a.index]
    assert (m.project == a.project).all()
    t = m.join(a.drop(columns="project"))
    rows = []
    for k, ys, cv in [
        ("206285", ["healing", "remission"], ["active"]),
        ("112366", ["response"], ["active"]),
        ("92415", ["response"], ["active"]),
        ("14580", ["response"], []),
        ("112366", ["ses_cd", "villi"], []),
        ("92415", ["mayo"], []),
        ("76925", ["fev1", "ratio", "laa", "perc15", "pi10"], ["age", "female", "packyears"]),
        ("48452", ["nas", "fibrosis", "inflammation"], []),
        ("89632", ["nas", "fibrosis", "inflammation"], []),
    ]:
        v = t[t.project.str.endswith(k)].copy()
        assert v.stage.eq("Clinical").all()
        for y in ys:
            bin = y in ["response", "healing", "remission"]
            w = v.copy()
            if not bin:
                w[y] = z(v[y])
            for model, terms in [("Joint", joint), ("Scores", marker), ("Programs", PC)]:
                if len(v) < 30 and model == "Joint":
                    continue
                for r in fit(w, y, terms, cv, linear=not bin):
                    rows.append(
                        dict(
                            study="GSE" + k,
                            model=model,
                            endpoint=y,
                            kind="follow-up" if bin else "baseline",
                            **r,
                        )
                    )
    u = pd.DataFrame(rows).drop(columns="people")
    u["q"] = u.groupby(["kind", "model"]).p.transform(st.false_discovery_control)
    out(u, "Clinical_transfer")
    print(
        u.query('q<.1 or (kind=="follow-up" and model=="Joint")')
        .round(4)
        .sort_values("q")
        .head(35)
        .to_string(index=False)
    )


if __name__ == "__main__":
    ibd()
    outcomes()
