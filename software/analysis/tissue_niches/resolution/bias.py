from pathlib import Path
import pandas as pd, numpy as np, scipy.stats as st, statsmodels.api as sm

D = Path(__file__).resolve().parent
raw = pd.read_pickle(D / "private/genes.pkl")
meta = pd.read_pickle(D / "private/scores.pkl")
patients = pd.read_pickle(D / "private/endpoints.pkl")
sigs = pd.read_table(D / "public/Trajectory_genes.tsv")
z = lambda x: (x - x.mean()) / x.std(ddof=0)
g1 = ["CXCL8", "S100A12"]
g2 = ["CXCL9", "CXCL10"]
out = []
for k, t in patients.items():
    ix = t["Initial"].index
    m = meta[k]
    g = raw[k]
    b = g.loc[m.week == 0]
    v = (g - b.mean()) / b.std(ddof=0)
    e = v[g1 + g2]
    assert np.isfinite(e).all().all()
    x = pd.DataFrame({"Intensity": e.mean(axis=1), "Bias": e[g1].mean(axis=1) - e[g2].mean(axis=1)})
    for lab in ["Cytotoxic", "IFN", "Stress", "Myeloid", "Cornified"]:
        genes = list(
            set(sigs.query('study=="GSE' + k + '" and program==@lab').genes.item().split("|"))
            - set(g1 + g2)
        )
        y = v[sorted(genes)].mean(axis=1)
        x[lab] = (y - y[m.week == 0].mean()) / y[m.week == 0].std(ddof=0)
    x["Difference"] = x.Cytotoxic - x.Stress
    x = x.join(m.iloc[:, :4])
    base = x[(x.week == 0) & (~x.ref)].set_index("who").loc[ix]
    post = (
        x[(x.week == (16 if k in ["130588", "140684"] else 12)) & (~x.ref)].set_index("who").loc[ix]
    )
    for lab in ["Cytotoxic", "IFN", "Stress", "Myeloid", "Cornified", "Difference"]:
        design = sm.add_constant(
            z(base[["Intensity", "Bias", lab]]).join(
                pd.get_dummies(base.arm, drop_first=True, dtype=float)
            )
        )
        assert np.linalg.matrix_rank(design) == design.shape[1]
        reg = sm.OLS(post[lab], design).fit(cov_type="HC3", use_t=True)
        for f in ["Intensity", "Bias"]:
            l, h = reg.conf_int().loc[f]
            out.append(
                dict(
                    study="GSE" + k,
                    n=len(ix),
                    program=lab,
                    predictor=f,
                    beta=reg.params[f],
                    lo=l,
                    hi=h,
                    p=reg.pvalues[f],
                )
            )
d = pd.DataFrame(out)
d["q"] = st.false_discovery_control(d.p)
d.to_csv(D / "public/Course_bias.tsv", sep="\t", index=False, float_format="%.9g")
pool = []
for (f, j), t in d.groupby(["predictor", "program"]):
    r = st.ttest_1samp(t.beta, 0)
    l, h = r.confidence_interval()
    pool.append(
        dict(
            program=j,
            predictor=f,
            n=t.n.sum(),
            studies=len(t),
            beta=t.beta.mean(),
            lo=l,
            hi=h,
            p=r.pvalue,
        )
    )
v = pd.DataFrame(pool)
v["q"] = st.false_discovery_control(v.p)
v.to_csv(D / "public/Course_bias_mean.tsv", sep="\t", index=False, float_format="%.9g")
print(v.round(3).to_string(index=False))
