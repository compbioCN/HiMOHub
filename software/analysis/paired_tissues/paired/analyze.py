"""Compute paired tissue scores and fixed transfer assessments. See design.md."""

import pickle
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats as st
import statsmodels.api as sm

D = Path(__file__).resolve().parent
R = D.parents[1]
V = R / "program_catalog/phenotype"
A = ["CXCL9", "CXCL10", "S100A12", "CXCL8"]
E = ["GZMA", "GZMB", "GZMH", "PRF1", "GNLY", "CCL5"]
T = ["CD3D", "CD3E", "CD3G", "TRBC1", "CD2", "CD247", "CD7"]
assert not set(A) & set(T + E)
raw = pickle.load(open(R / "regulatory_evidence/paired/inputs.pkl", "rb"))
_, P, *_ = pickle.load(open(R / "multiomics/response/paired14.pkl", "rb"))


def pasi(t):
    return pd.concat([P[d, "skin", t] for d in ("adalimumab", "ustekinumab")])


arm = np.array([int(i in P["adalimumab", "skin", 0].index) for i in pasi(0).index])


def z(x, r=None):
    if r is None:
        r = x
    return (x - r.mean()) / r.std(ddof=0)


def score(x, g, r=None):
    if r is None:
        r = x
    c = x[g].copy().astype(float)
    ref = r[g].copy().astype(float)
    assert np.isfinite(c).all().all() and np.isfinite(ref).all().all() and (ref.std() > 0).all()
    return z(z(c, ref).mean(axis=1), z(ref).mean(axis=1))


def calc(b, l, b0=None, l0=None):
    assert b.index.equals(l.index) and b.index.is_unique
    return pd.DataFrame(
        dict(b=score(b, A, b0), l=score(l, A, l0), eff=score(l, E, l0), tcell=score(l, T, l0))
    )


sites = []
stats = []
hold = []
groups = []
store = {}
local = {}
calibration = []
predictions = {}
rng = np.random.default_rng(34766)


def reg(d, study, family, y, cov=["b"], x="l", time="index"):
    g = d[[x, y, *cov]].dropna()
    v = z(g)
    cov = [u for u in cov if g[u].std() > 1e-8]
    assert np.linalg.matrix_rank(sm.add_constant(v[[x] + cov])) == len(cov) + 2
    f = sm.OLS(v[y], sm.add_constant(v[[x] + cov])).fit(cov_type="HC3", use_t=True)
    lo, hi = f.conf_int().loc[x]
    stats.append(
        dict(
            study=study,
            family=family,
            time=time,
            outcome=y,
            adjusted_for="|".join(cov),
            predictor=x,
            n=len(g),
            beta=f.params[x],
            lo=lo,
            hi=hi,
            p=f.pvalues[x],
        )
    )


def strata(d, study, time="index"):
    h = (d.l.rank() - 0.5) / len(d) >= 2 / 3
    lo = (d.b.rank() - 0.5) / len(d) < 0.5
    d["high"] = h
    d["low"] = lo
    a, b, c, e = [int(r.sum()) for r in (lo & h, ~lo & h, lo & ~h, ~lo & ~h)]
    ci = st.binomtest(a, len(d)).proportion_ci()
    rr = st.pearsonr(d.b, d.l)
    groups.append(
        dict(
            study=study,
            time=time,
            n=len(d),
            local_high_blood_low=a,
            local_high_blood_upper=b,
            local_lower_blood_low=c,
            local_lower_blood_upper=e,
            share=a / len(d),
            lo=ci.low,
            hi=ci.high,
            paired_r=rr.statistic,
            p=rr.pvalue,
        )
    )


def compare(y, p, q, study, outcome, source, ntrain):
    assert y.index.equals(p.index) and p.index.equals(q.index)
    a = (y - p).abs()
    b = (y - q).abs()
    loss = (a - b).to_numpy()
    ci = np.quantile(rng.choice(loss, (10000, len(y))).mean(1), [0.025, 0.975])
    hold.append(
        dict(
            study=study,
            outcome=outcome,
            training=source,
            n_train=ntrain,
            n=len(y),
            mae_blood=a.mean(),
            mae_both=b.mean(),
            delta=loss.mean(),
            lo=ci[0],
            hi=ci[1],
            rmse_blood=np.sqrt((a * a).mean()),
            rmse_both=np.sqrt((b * b).mean()),
        )
    )
    predictions[study, outcome] = pd.DataFrame(dict(y=y, p=p, q=q))


def predict(train, te, col, y, w=None):
    col = [u for u in col if train[u].std() > 1e-8]
    X = sm.add_constant(train[col], has_constant="add")
    assert np.linalg.matrix_rank(X) == X.shape[1]
    m = sm.WLS(train[y], X, weights=w if w is not None else np.ones(len(X))).fit()
    return m.predict(sm.add_constant(te[col], has_constant="add")), m.params


def transfer(name, d, training):
    tr = pd.concat([local[n].assign(w=1 / len(local[n])) for n in training])
    expected, coef = predict(tr, d, ["b"], "l", tr.w)
    d["extra"] = d.l - expected
    calibration.append(
        dict(
            study=name,
            training="|".join(training),
            n_train=len(tr),
            n=len(d),
            intercept=coef["const"],
            slope=coef.b,
        )
    )
    tr["extra"] = tr.l - coef["const"] - coef.b * tr.b
    p, _ = predict(tr, d, ["b"], "eff", tr.w)
    q, _ = predict(tr, d, ["b", "extra"], "eff", tr.w)
    compare(d.eff, p, q, name, "effector", "|".join(training), len(tr))
    reg(d, name, "effector", "eff", x="extra")
    reg(d, name, "effector_adjusted", "eff", ["b", "tcell"], x="extra")


base = {"14509": "0", "148877": "D-07", "148871": "SCREENING"}
names = {"14509": "Psoriasis", "148877": "Stable COPD", "148871": "Acute COPD"}
for k, t in base.items():
    n = names[k]
    d = calc(*raw[k, t])
    strata(d, n)
    local[n] = d
    if k == "14509":
        assert d.index.equals(pasi(0).index)
        d["pasi"] = pasi(0)
        d["arm"] = arm
        reg(d, n, "PASI", "pasi", ["b", "arm"])
for n, d in local.items():
    transfer(n, d, [j for j in local if j != n])
for (k, t), (b, l) in raw.items():
    if t == base[k]:
        continue
    n = names[k]
    d0 = local[n]
    d = calc(b, l, *raw[k, base[k]])
    strata(d, n, t)
    f = d.index.intersection(d0.index)
    change = d.loc[f, ["b", "l", "eff"]] - d0.loc[f, ["b", "l", "eff"]]
    change["local0"] = d0.l
    change["eff0"] = d0.eff
    change["blood0"] = d0.b
    cov = ["b", "blood0", "local0", "eff0"]
    if k == "14509":
        assert d.index.equals(pasi(int(t)).index)
        change["arm"] = d0.arm
        cov.append("arm")
        if t == "12":
            change["pasi"] = pasi(12) - pasi(0)
            change["pasi0"] = pasi(0)
            reg(change, n, "PASI", "pasi", ["b", "blood0", "local0", "pasi0", "arm"], time=t)
    reg(change, n, "changes", "eff", cov, time=t)
    store[n, t] = [d, change]
# IBDverse. Donor matching alone is available here.
m = pd.read_table(V / "cell_meta.tsv", dtype={"dx": str})
ar = np.load(V / "cell_scores.npz")
x = pd.DataFrame(ar["arr"].astype(float), columns=ar["genes"])
sel = m[m.p.str.startswith("0e5c75") & (m.dx == "02.01") & (m.dn >= 20) & (m.depth >= 10000)]


def get(site, c):
    h = sel[(sel.tissue == site) & (sel.cluster == c)].copy()
    h["pos"] = h.index
    assert h.donor.is_unique
    return h.set_index("donor")


ids = get("blood", "Total").index
for site in ("blood", "ileum"):
    for c in ("Total", "T", "MonoMac"):
        ids = ids.intersection(get(site, c).index)
assert len(ids) == 64


def expr(s, c, subset=ids):
    return x.loc[get(s, c).loc[subset, "pos"].to_numpy()].set_axis(subset)


d = calc(expr("blood", "Total"), expr("ileum", "Total"))
n = "IBDverse CD"
strata(d, n)
transfer(n, d, list(names.values()))
local[n] = d
d["inflamed"] = (get("ileum", "Total").inflammation == "inflamed").astype(float)
for c in ["T", "MonoMac", "Epithelial", "Plasma", "B"]:
    f = ids.intersection(get("ileum", c).index)
    d[c + "_share"] = get("ileum", c).dn / get("ileum", "Total").dn
    reg(d, n, "cell_fraction", c + "_share", x="extra")
    if c in ("T", "MonoMac"):
        d[c + "_eff"] = score(expr("ileum", c, f), E)
        reg(d, n, "within_cell", c + "_eff", ["b", c + "_share"], x="extra")
reg(d, n, "annotation", "inflamed", x="extra")
# Exploratory branch resolved within named populations
d["myeloid4"] = score(expr("ileum", "MonoMac"), A)
d["myeloidIFN"] = score(expr("ileum", "MonoMac"), A[:2])
d["myeloidS100"] = score(expr("ileum", "MonoMac"), A[2:])
reg(d, n, "cross_cell", "T_eff", ["b", "T_share", "MonoMac_share"], x="myeloid4")
for q, r in [("myeloidIFN", "myeloidS100"), ("myeloidS100", "myeloidIFN")]:
    reg(d, n, "cross_cell", "T_eff", ["b", "T_share", "MonoMac_share", r], x=q)
mm = st.pearsonr(d.extra, d.MonoMac_share)
raw_mono = [
    dict(
        study=n,
        tissue="ileum",
        lineage="MonoMac",
        n=len(d),
        r=mm.statistic,
        p=mm.pvalue,
        lo=mm.confidence_interval().low,
        hi=mm.confidence_interval().high,
    )
]
sources = []
for tissue in ("blood", "ileum"):
    for c in ["T", "MonoMac", "Epithelial", "Plasma", "B", "DC", "NK"]:
        f = ids.intersection(get(tissue, c).index)
        if len(f) < 12:
            continue
        for label, g in [("four_markers", A), ("effector", E)] + [(a, [a]) for a in A + E]:

            def cts(t):
                cpms = 2 ** expr(tissue, t, f)[g] - 1
                return cpms.sum(axis=1) * get(tissue, t).loc[f, "depth"] / 1e6

            total = cts("Total")
            u = cts(c)
            ratio = (u / total).where(total > 0.5)
            assert (u <= total + 0.15).all()
            sources.append(
                dict(
                    tissue=tissue,
                    lineage=c,
                    feature=label,
                    n_matched=len(f),
                    cells=int(get(tissue, c).loc[f, "dn"].sum()),
                    total_cells=int(get(tissue, "Total").loc[f, "dn"].sum()),
                    n_positive_total=ratio.count(),
                    pooled=u.sum() / total.sum() if total.sum() > 0.5 else np.nan,
                    median=ratio.median(),
                    q1=ratio.quantile(0.25),
                    q3=ratio.quantile(0.75),
                )
            )
# IBDome. Site- and day-matched RNA, histology and serum
g = pd.read_table(V / "mucosa_expression.tsv")
s = pd.read_table(V / "mucosa_serum.tsv").rename(columns={"IL8": "CXCL8", "EN-RAGE": "S100A12"})
meta = pd.read_table(V / "mucosa_meta.tsv")
idx = (
    pd.read_table(R / "program_families/clinical/data/index_site.tsv")
    .set_index("site_idx")
    .loc[meta.site_idx]
    .reset_index()
)
assert (
    len(idx) == idx.person.nunique() == 186
    and np.allclose(idx.pathology, meta.pathology)
    and np.allclose(idx.CXCL9, s.CXCL9)
)
clinical = ["age", "female", "ileal", "resected"]
expdata = {names[k]: raw[k, t] for k, t in base.items()}
expdata["IBDverse CD"] = (expr("blood", "Total"), expr("ileum", "Total"))
for dx, h in meta.groupby("dx"):
    n = "IBDome " + dx
    i = h.index
    expdata[n] = (s.loc[i], g.loc[i])
    d = calc(s.loc[i], g.loc[i]).join(h)
    d["endoscopy"] = idx.endoscopy
    strata(d, n)
    local[n] = d
    for y in ("pathology", "endoscopy"):
        reg(d, n, "intestinal_activity", y, ["b", "Berlin", *clinical])
        reg(d, n, "IPSS_adjusted", y, ["b", "IPSS", "Berlin", *clinical])
    reg(d, n, "biopsy", "eff", ["b"])
    reg(d, n, "biopsy_adjusted", "eff", ["b", "tcell"])
    # Exploratory site restriction to separate surgical and biopsy material.
    site = "ileum" if dx == "CD" else "colorectum"
    common = d.loc[idx.loc[i, "region"].eq(site)]
    for blood in ("all", "lower half"):
        for proc in ("all", "biopsy"):
            h1 = common if blood == "all" else common[common.low]
            h1 = h1 if proc == "all" else h1[h1.resected == 0]
            cov = ["b", "IPSS", "age", "female", "Berlin"] + (["resected"] if proc == "all" else [])
            v = sm.add_constant(h1[["l", *cov]])
            fit = sm.OLS(h1.pathology, v).fit(cov_type="HC3", use_t=True)
            assert fit.get_influence().hat_matrix_diag.max() < 0.999
            lo, hi = fit.conf_int().loc["l"]
            sites.append(
                dict(
                    study=n,
                    site=site,
                    serum=blood,
                    material=proc,
                    n=len(h1),
                    adjusted_for="|".join(cov),
                    points_per_sd=fit.params["l"],
                    lo=lo,
                    hi=hi,
                    p=fit.pvalues["l"],
                )
            )
            if proc == "biopsy" and blood == "lower half":
                reg(h1, n, "restricted", "pathology", cov)
    for cen, r in h.groupby("center"):
        j = r.index
        f = i.difference(j)
        tr = calc(s.loc[f], g.loc[f]).join(h.loc[f])
        te = calc(s.loc[j], g.loc[j], s.loc[f], g.loc[f]).join(h.loc[j])
        exp, coef = predict(tr, te, ["b"], "l")
        te["extra"] = te.l - exp
        tr["extra"] = tr.l - coef["const"] - coef.b * tr.b
        calibration.append(
            dict(
                study=n + " " + cen,
                training=n + " " + tr.center.iloc[0],
                n_train=len(tr),
                n=len(te),
                intercept=coef["const"],
                slope=coef.b,
            )
        )
        p, _ = predict(tr, te, ["b", *clinical], "pathology")
        q, _ = predict(tr, te, ["b", *clinical, "extra"], "pathology")
        compare(te.pathology, p, q, n + " " + cen, "pathology", tr.center.iloc[0], len(tr))
        d.loc[j, "held_extra"] = te.extra
    reg(d, n, "center_transfer", "pathology", ["b", "Berlin", *clinical], x="held_extra")
# Exploratory contrast between CXCL9/10 and CXCL8/S100A12 modules in local RNA
for n, (b, l) in expdata.items():
    d = local[n]
    d["ifn"] = score(l, A[:2])
    d["s100"] = score(l, A[2:])
    d["b_ifn"] = score(b, A[:2])
    d["b_s100"] = score(b, A[2:])
    for y in ["eff"] + (["pathology"] if "pathology" in d else []):
        cv = ["b_ifn", "b_s100"] + (["tcell"] if y == "eff" else ["Berlin", *clinical])
        for q, r in [("ifn", "s100"), ("s100", "ifn")]:
            reg(d, n, "branches_" + y, y, [*cv, r], x=q)
        d["balance"] = d["ifn"] - d["s100"]
        d["sum"] = d["ifn"] + d["s100"]
        reg(d, n, "balance_" + y, y, [*cv, "sum"], x="balance")
# Preplanned relative subgroup comparisons within lower circulation half
contrast = []
for n, d in local.items():
    f = d[d.low]
    for y in ["eff"] + (["pathology"] if "pathology" in d else []):
        a = f[f.high][y]
        b = f[~f.high][y]
        test = st.ttest_ind(a, b, equal_var=False)
        ci = test.confidence_interval()
        contrast.append(
            dict(
                study=n,
                outcome=y,
                n_high=len(a),
                n_other=len(b),
                resected_high=int(f[f.high].resected.sum()) if "resected" in f else None,
                resected_other=int(f[~f.high].resected.sum()) if "resected" in f else None,
                mean_high=a.mean(),
                mean_other=b.mean(),
                difference=a.mean() - b.mean(),
                lo=ci.low,
                hi=ci.high,
                p=test.pvalue,
            )
        )
for name, tbl, group in [
    ("myeloid", raw_mono, None),
    ("sites", sites, None),
    ("effects", stats, "family"),
    ("profiles", groups, None),
    ("holdout", hold, None),
    ("training", calibration, None),
    ("lineages", sources, None),
    ("contrasts", contrast, "outcome"),
]:
    a = pd.DataFrame(tbl)
    if "p" in a:
        assert a.p.notna().all()
        a["q"] = (
            a.groupby(group).p.transform(st.false_discovery_control)
            if group
            else st.false_discovery_control(a.p)
        )
    if name == "effects":
        qsites = pd.DataFrame(sites)
        qsites["q"] = st.false_discovery_control(qsites.p)
        qs = qsites.query("serum=='lower half' and material=='biopsy'").set_index("study").q
        subset = a.family == "restricted"
        a.loc[subset, "q"] = a.loc[subset, "study"].map(qs)
        assert a.q.notna().all()
    a.to_csv(D / "public" / (name + ".tsv"), sep="\t", index=False, float_format="%.10g")
    if name not in ("lineages", "training"):
        print(a.round(4).to_string(index=False))
pickle.dump((local, store, predictions), open(D / "local/scores.pkl", "wb"))
