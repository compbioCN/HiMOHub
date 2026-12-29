from pathlib import Path
import numpy as np, pandas as pd, scipy.stats as st, statsmodels.api as sm

W = Path(__file__).resolve().parent
R = W.parents[1]
C = W / "data"
P = W / "public"
panels = {
    r.panel: r.genes.split(", ")
    for r in pd.read_table(R / "clinical_validation/clinical/public/Markers.tsv").itertuples()
}
outcomes = ["S100", "Early", "Tcell"]


def get(i):
    return pd.read_pickle(C / f"{i}.pkl")


def write(df, name):
    df.to_csv(P / (name + ".tsv"), sep="\t", index=False, float_format="%.10g", na_rep="NA")


def z(x, r=None):
    if r is None:
        r = x
    assert np.isfinite(r.values).all()
    assert np.all(r.std(ddof=0) > 1e-9), r.std(ddof=0)
    return (x - r.mean()) / r.std(ddof=0)


def score(x, r=None):
    if r is None:
        r = x
    results = {}
    for key, genes in panels.items():
        cols = [g for g in genes if g in x and r[g].std(ddof=0) > 1e-9]
        if key in ["Local", "NeutrophilPair", "IFNpair"]:
            assert len(cols) == len(genes)
        if not cols:
            continue
        results[key] = z(z(x[cols], r[cols]).mean(axis=1), z(r[cols]).mean(axis=1))
    return pd.DataFrame(results)


def adj(d, keys=None, p="p"):
    q = pd.Series(np.nan, index=d.index)
    for _, u in d.groupby(keys) if keys else [(None, d)]:
        a = u[p].dropna()
        if len(a):
            q.loc[a.index] = st.false_discovery_control(a)
    return q


def model(d, outcome, cov):
    a = z(d[cov + [outcome]])
    assert np.linalg.matrix_rank(sm.add_constant(a[cov])) == len(cov) + 1
    fit = sm.OLS(a[outcome], sm.add_constant(a[cov])).fit(cov_type="HC3", use_t=True)
    return fit


def coef(fit, key):
    line = fit.t_test(key)
    lo, hi = line.conf_int()[0]
    return dict(
        beta=line.effect.item(), se=line.sd.item(), lo=lo, hi=hi, p=np.asarray(line.pvalue).item()
    )


def classify(d):
    h = (d.Local.rank() - 0.5) / len(d) >= 2 / 3
    lo = (d.b_Local.rank() - 0.5) / len(d) < 0.5
    return d.assign(local_high=h, blood_low=lo, discordant=h & lo)


def get_cd():
    m, x = get(100833)
    m["who"] = m.title.str.extract(r"(subject_\d+)")
    m["week"] = m.m_visit.str.lower().map({"": 0, "week 6": 6, "week 22": 22})
    m["site"] = m.m_tissue
    m["active"] = m.m_inflammation.map({"Inflamed area": 1, "Non-involved area": 0})
    m["age"] = m["m_age (yr)"].where(m.m_visit.eq(""), m.m_age)
    m["arm"] = m.m_treatment_group.str.replace("Placebo", "PBO").str.split("_").str[0]
    assert m.who.notna().all() and m.groupby("who").m_Sex.nunique().max() == 1
    m = m.dropna(subset=["week"]).copy()
    m.week = m.week.astype(int)
    b = m[m.site.eq("Blood")]
    l = m[m.active.notna()]
    assert b.groupby(["who", "week"]).size().max() == 1
    assert ((m[m.week.eq(0)]).groupby("who").age.nunique() == 1).all()
    assert b[b.week.eq(0)].shape[0] == 204 and l[l.week.eq(0)].shape[0] == 327
    print(
        "Age changes",
        m.groupby("who").age.nunique().value_counts().to_dict(),
        "arm",
        m[m.week.ne(0)].groupby("who").arm.nunique().value_counts().to_dict(),
    )
    # Equal weight by status and anatomical segment, combining technical replicates.
    B = x.loc[b.index].set_index([b.who, b.week])
    L = (
        x.loc[l.index]
        .set_index([l.who, l.week, l.site, l.active])
        .groupby(level=[0, 1, 2, 3])
        .mean()
    )
    S = L.groupby(level=[0, 1, 2]).mean().groupby(level=[0, 1]).mean()
    ids = S.xs(0, level="week").index.intersection(B.xs(0, level="week").index)
    ref = S.xs(0, level="week").loc[ids]
    blood = B.xs(0, level="week").loc[ids]
    assert len(ids) == 67
    print("paired", len(ids), "locations", len(L.xs(0, level="week").loc[ids]))
    lsc = score(L, ref)
    bsc = score(B, blood)
    meta = m[m.week.ne(0)].groupby("who").arm.first()
    pd.to_pickle((lsc, bsc, meta, m), C / "cd.pkl")
    return ref, blood


if __name__ == "__main__":
    cohorts = {}
    kin = []
    reg = []
    labels = []
    x0, y0 = get_cd()
    cohorts["CD"] = (100833, "Gut", x0, y0)
    treatment = {}
    for k in [119314, 124180, 104468, 71370]:
        m, x = get(k)
        if k == 119314:
            m[["site", "arm", "week", "who"]] = m.title.str.extract(".*: (.*)_(.*)_(.*)_(.*)$")
            ids = m.groupby("who").size().loc[lambda x: x == 4].index
            m = m[m.who.isin(ids)]
            assert (
                len(ids) == 19
                and m.groupby("who")[["arm", "m_age", "m_gender"]].nunique().max().max() == 1
            )
            assert (m.tissue == m.site.str.lower()).all()
            treatment["arm"] = m.groupby("who").arm.first()
            tx = x.loc[m.index].set_index([m.who, m.week, m.site]).sort_index()
            assert tx.index.is_unique
            treatment["base"] = tx.xs("Pretreatment", level="week")
            treatment["post"] = tx.xs("Post-treatment", level="week")
            pd.to_pickle(treatment, C / "copd.pkl")
            m = m[m.week.eq("Pretreatment")]
            sites = [("COPD", "sputum")]
            blood = "blood"
        if k == 104468:
            m = m[m["m_disease state"].eq("Asthma")].copy()
            m["who"] = m["m_sample id"]
            assert (m.title.str.split("_").str[0] == m.who).all()
            assert m.groupby("who")[["m_gender", "m_age"]].nunique().max().max() == 1
            sites = [("Asthma", "airway"), ("Asthma", "nasal")]
            blood = "PBMC"
        if k == 124180:
            m = m[m.m_copd.eq("case")].copy()
            m["who"] = m.title.str.split("_").str[0]
            assert m.groupby("who")[["m_Sex", "m_age", "m_fev1pp"]].nunique().max().max() == 1
            sites = [("COPD", "airway"), ("COPD", "BAL")]
            blood = "blood"
        if k == 71370:
            m = m[m["m_disease state"].eq("RA")].copy()
            m["who"] = m.m_individual
            sites = [("RA", "synovial_fluid")]
            blood = "blood"
        t = x.loc[m.index].set_index([m.who, m.tissue])
        assert t.index.is_unique
        for dx, site in sites:
            a = t.xs(site, level="tissue")
            b = t.xs(blood, level="tissue")
            ids = a.index.intersection(b.index)
            cohorts[dx if k == 119314 else dx + "_" + site] = (k, site, a.loc[ids], b.loc[ids])
    scored = {}
    for label, (k, site, x, y) in cohorts.items():
        assert x.index.equals(y.index) and x.index.is_unique
        d = classify(score(x).join(score(y).add_prefix("b_")))
        scored[label] = d
        counts = dict(study="GSE" + str(k), disease=label.split("_")[0], site=site, n=len(d))
        r = st.pearsonr(d.Local, d.b_Local)
        h = d.local_high
        o = d.blood_low
        labels.append(
            dict(
                **counts,
                local_high_blood_low=int((h & o).sum()),
                local_high_other=int((h & ~o).sum()),
                other_blood_low=int((~h & o).sum()),
                other_other=int((~h & ~o).sum()),
                paired_r=r.statistic,
                paired_p=r.pvalue,
            )
        )
        if len(d) < 18:
            continue
        for outcome in outcomes:
            assert len(set(x) & set(panels[outcome])) >= 0.9 * len(panels[outcome])
            cov = ["NeutrophilPair", "IFNpair", "b_NeutrophilPair", "b_IFNpair"]
            for spec in (
                ["Primary", "Lineages", "Common13"] if label == "CD" else ["Primary", "Common13"]
            ):
                if spec == "Common13" and outcome != "Early":
                    continue
                aug = ["Myeloid", "Epithelial", "Tmarkers"] if spec == "Lineages" else []
                df = d.copy()
                if spec == "Common13":
                    df["Early"] = score(x.drop(columns=["CCL3"], errors="ignore")).Early
                fit = model(df, outcome, cov + aug)
                for term, key in [
                    ("Local8_12", "NeutrophilPair"),
                    ("Local9_10", "IFNpair"),
                    ("Difference", "NeutrophilPair - IFNpair"),
                    ("Blood8_12", "b_NeutrophilPair"),
                    ("Blood9_10", "b_IFNpair"),
                ]:
                    reg.append(
                        dict(**counts, outcome=outcome, model=spec, term=term, **coef(fit, key))
                    )
            fit = model(d, outcome, ["Local", "b_Local"])
            kin.append(dict(**counts, outcome=outcome, **coef(fit, "Local")))
    pd.to_pickle(scored, C / "score.pkl")
    L = pd.DataFrame(labels)
    write(L, "cohorts")
    print(L.to_string(index=False))
    K = pd.DataFrame(kin)
    K["q"] = adj(K)
    write(K, "local")
    T = pd.DataFrame(reg)
    T["q"] = adj(T, ["model", "term"])
    write(T, "pair_slopes")
    print(T.query('term=="Difference"').round(4).to_string(index=False))
    out = []
    for (spec, term, outcome), g in T[T.model.ne("Lineages")].groupby(["model", "term", "outcome"]):
        assert len(g) == 2
        w = 1 / g.se**2
        e = np.average(g.beta, weights=w)
        se = 1 / np.sqrt(w.sum())
        Q = (w * (g.beta - e) ** 2).sum()
        out.append(
            dict(
                model=spec,
                term=term,
                outcome=outcome,
                n=g.n.sum(),
                studies=len(g),
                beta=e,
                se=se,
                lo=e - 1.96 * se,
                hi=e + 1.96 * se,
                p=2 * st.norm.sf(abs(e / se)),
                Q=Q,
                Q_p=st.chi2.sf(Q, 1),
                I2=max(0, 1 - 1 / Q),
            )
        )
    O = pd.DataFrame(out)
    O["q"] = adj(O, ["model", "term"])
    write(O, "pooled")
    print(O.query('term=="Difference"').round(5).to_string(index=False))
