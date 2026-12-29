"""Location contrasts, multicentre transfer and measured tissue programs."""

import pandas as pd, numpy as np, statsmodels.api as sm
from pathlib import Path
from scipy import stats as st
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline

D = Path(__file__).resolve().parent
R = D.parents[1]
O = D / "public"
u, Y, meta, panels = pd.read_pickle(D / "input.pkl")
idx = (
    pd.read_table(R / "program_families/clinical/data/index_site.tsv")
    .set_index("site_idx")
    .loc[meta.site_idx]
    .reset_index()
)
pairs = pd.read_table(R / "program_families/clinical/data/pairs.tsv")
file = R / "paired_tissues/paired/local/scores.pkl"
orig = pd.read_pickle(file)[0]
assert idx.person.nunique() == len(meta) == 186 and np.allclose(idx.pathology, meta.pathology)
assert pairs.person.is_unique and pairs.day.is_unique
seed = np.random.default_rng(41266)
panels["S100"] = [x for x in panels["S100"] if x != "CXCL8"]
panels.update(
    IFNpair=["CXCL9", "CXCL10"],
    NeutrophilPair=["CXCL8", "S100A12"],
    Myeloid=["CSF1R", "TYROBP", "LST1", "AIF1", "FCER1G"],
    Epithelial=["EPCAM", "KRT8", "KRT18", "KRT19"],
    Tmarkers=["CD3D", "CD3E", "TRAC", "CD2"],
)
sel = [
    "Local",
    "IFNpair",
    "NeutrophilPair",
    "S100",
    "Early",
    "Complement",
    "Tcell",
    "Myeloid",
    "Epithelial",
    "Tmarkers",
    "Phagocyte",
]


def z(t, r=None):
    r = t if r is None else r
    return (t - r.mean()) / r.std(ddof=0)


def transform(t, r):
    g = z(t, r)
    a = pd.DataFrame({k: g[panels[k]].mean(1) for k in sel})
    return z(a, a.loc[r.index])


def stat(a, b):
    n = len(a)
    x, y = st.zscore(st.rankdata(a)), st.zscore(st.rankdata(b))
    rho = x @ y / n
    m = 50000
    null = x[seed.random((m, n)).argsort(1)] @ y / n
    p = (1 + (abs(null) >= abs(rho) - 1e-10).sum()) / (m + 1)
    ids = seed.integers(n, size=(10000, n))
    q = st.zscore(st.rankdata(a[ids], axis=1), axis=1) * st.zscore(
        st.rankdata(b[ids], axis=1), axis=1
    )
    lo, hi = np.nanquantile(q.mean(1), [0.025, 0.975])
    return dict(n=n, rho=rho, lo=lo, hi=hi, p=p)


def save(z, k):
    z.to_csv(O / (k + ".tsv"), sep="\t", index=False)


def cross(X, y, tr, te):
    mask = np.isfinite(X[tr]).mean(axis=0) >= 0.8
    model = make_pipeline(
        SimpleImputer(strategy="median"),
        StandardScaler(),
        RidgeCV(alphas=np.logspace(-2.0, 4.0, 31)),
    )
    model.fit(X[tr][:, mask], y[tr])
    return model.predict(X[te][:, mask]), model[-1].alpha_, sum(mask)


def ols(d, y, k, adjust):
    v = z(d[[y, k, *adjust]].dropna())
    fit = sm.OLS(v[y], sm.add_constant(v[[k, *adjust]])).fit(cov_type="HC3", use_t=True)
    l, h = fit.conf_int().loc[k]
    return dict(n=len(v), beta=fit.params[k], lo=l, hi=h, p=fit.pvalues[k])


res = []
points = []
gains = []
trained = []
proj = []
activity = []
decom = []
for dx, g in meta.groupby("dx"):
    ind = g.index
    site = g.site_idx
    L = orig["IBDome " + dx].copy()
    sig = transform(Y, Y.loc[site])
    yy = sig.loc[site].set_axis(ind)
    assert np.allclose(yy.Local, L.l, atol=1e-6)
    w = u.join(sig)
    v = pairs[pairs.dx.eq(dx)]
    y = w.merge(v[["person", "day"]], on=["person", "day"])
    y = (
        y[y.region.isin(["ileum", "colorectum"])]
        .sort_values(["day", "resected", "tissue"])
        .drop_duplicates(["day", "region"])
    )
    A, B = [y[y.region.eq(q)].set_index("day").reindex(v.day) for q in ["colorectum", "ileum"]]
    assert np.allclose(A.pathology - B.pathology, v.pathology.values) and np.allclose(
        A.IPSS, B.IPSS
    )
    t = A[sel + ["pathology"]] - B[sel + ["pathology"]]
    t["same_proc"] = A.resected.eq(B.resected)
    for k in sel:
        r = stat(t[k].values, t.pathology.values)
        res.append(dict(disease=dx, panel=k, **r))
    t["disease"] = dx
    points.append(t.reset_index(drop=True))
    # Remove the lineages and quantify independent conditional contributions in gut RNA.
    d = pd.concat([L, yy], axis=1)
    for k in ["Local", "IFNpair", "NeutrophilPair", "Early", "S100", "Complement"]:
        covs = ["b", "IPSS", "age", "female", "resected", "ileal", "Berlin"]
        for label, c in [
            ("Serum", covs),
            ("Lineages", covs + ["Myeloid", "Epithelial", "Tmarkers"]),
        ]:
            activity.append(dict(disease=dx, panel=k, model=label, **ols(d, "pathology", k, c)))
    for outcome in ["Early", "S100", "Complement", "Tcell", "pathology"]:
        v = z(
            d[
                [
                    "IFNpair",
                    "NeutrophilPair",
                    "b_ifn",
                    "b_s100",
                    "IPSS",
                    "age",
                    "female",
                    "ileal",
                    "resected",
                    "Berlin",
                    "Myeloid",
                    "Epithelial",
                    "Tmarkers",
                    outcome,
                ]
            ]
        )
        model = sm.OLS(v[outcome], sm.add_constant(v.drop(columns=outcome))).fit(
            cov_type="HC3", use_t=True
        )
        for test in ["IFNpair", "NeutrophilPair", "NeutrophilPair - IFNpair"]:
            line = model.t_test(test)
            l, h = line.conf_int()[0]
            decom.append(
                dict(
                    disease=dx,
                    outcome=outcome,
                    term=test,
                    n=len(d),
                    beta=line.effect.item(),
                    lo=l,
                    hi=h,
                    p=np.asarray(line.pvalue).item(),
                )
            )
    # Leave one centre out, fit only in the other centre.
    proc = idx.loc[ind, ["age", "female", "ileal", "resected"]].values
    ser = idx.loc[ind].filter(regex="^OID").values
    y = g.pathology.values
    assert ser.shape[1] == 92 and np.allclose(idx.loc[ind].pathology, y)
    h = pd.DataFrame(dict(center=g.center, dx=dx, observed=y))
    base = np.column_stack([proc, ser])
    for center in sorted(g.center.unique()):
        te = (g.center == center).values
        tr = ~te
        r = transform(Y, Y.loc[site[tr]]).loc[site].values
        for tag, cols in [
            ("Serum", []),
            ("Add local", ["Local"]),
            ("Add lineages", ["Myeloid", "Epithelial", "Tmarkers"]),
            ("Add both", ["Local", "Myeloid", "Epithelial", "Tmarkers"]),
            ("Add two pairs", ["IFNpair", "NeutrophilPair"]),
        ]:
            X = np.column_stack([base, r[:, [sel.index(n) for n in cols]]])
            pr, lam, nf = cross(X, y, tr, te)
            h.loc[g.index[te], tag] = pr
            trained.append(
                dict(
                    disease=dx,
                    model=tag,
                    test_center=center,
                    train_n=sum(tr),
                    test_n=sum(te),
                    features=nf,
                    penalty=lam,
                )
            )
    for center in ["Both", *sorted(h.center.unique())]:
        v = h if center == "Both" else h[h.center == center]
        for base, ext in [
            ("Serum", "Add local"),
            ("Serum", "Add lineages"),
            ("Add lineages", "Add both"),
            ("Serum", "Add two pairs"),
        ]:
            dist = (v[base] - v.observed).abs()
            err = (v[ext] - v.observed).abs()
            test = st.ttest_rel(dist, err)
            ci = test.confidence_interval()
            gains.append(
                dict(
                    disease=dx,
                    holdout=center,
                    baseline=base,
                    extended=ext,
                    n=len(v),
                    mae=dist.mean(),
                    new_mae=err.mean(),
                    gain=dist.mean() - err.mean(),
                    lo=ci.low,
                    hi=ci.high,
                    p=test.pvalue,
                )
            )
    proj.append(h)
for a, k, group in [
    (res, "Site_contrasts", None),
    (gains, "Protein_transfer", None),
    (trained, "Training", None),
    (activity, "Pathology", None),
    (decom, "Pairs_in_tissue", None),
]:
    w = pd.DataFrame(a)
    if "p" in w:
        w["q"] = st.false_discovery_control(w.p)
    save(w, k)
    print(
        k,
        w.query("q<0.05")
        .drop(columns=["lo", "hi"], errors="ignore")
        .round(4)
        .to_string(index=False)[:650]
        if "q" in w
        else "",
    )
pd.to_pickle((pd.concat(points), pd.concat(proj)), D / "points.pkl")
save(pd.DataFrame([dict(panel=k, genes=", ".join(panels[k])) for k in sel]), "Markers")
