from pathlib import Path
import pandas as pd, numpy as np, scipy.stats as st
import statsmodels.api as sm

D = Path(__file__).resolve().parent
P = D / "public"
Q = D / "private"
s = pd.read_pickle(Q / "endpoints.pkl")
V = pd.read_pickle(Q / "scores.pkl")
labels = [
    "Cytotoxic",
    "IFN",
    "Myeloid",
    "Stress",
    "Cornified",
    "Tcell",
    "Effector",
    "Keratin",
    "OAS",
    "Differentiation",
    "MNP",
]


def save(name, rows, by=None):
    t = pd.DataFrame(rows)
    if "p" in t:
        assert np.isfinite(t.p).all()
        if by:
            t["q"] = t.groupby(by).p.transform(st.false_discovery_control)
        else:
            t["q"] = st.false_discovery_control(t.p)
    t.to_csv(P / (name + ".tsv"), sep="\t", index=False, float_format="%.9g")
    return t


def tt(y):
    fit = st.ttest_1samp(y, 0)
    l, h = fit.confidence_interval()
    return dict(n=len(y), beta=y.mean(), lo=l, hi=h, p=fit.pvalue)


def mod(y, X, name):
    X = sm.add_constant(X)
    assert np.linalg.matrix_rank(X) == len(X.columns)
    fit = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
    l, h = fit.conf_int().loc[name]
    return dict(n=len(y), beta=fit.params[name], lo=l, hi=h, p=fit.pvalues[name])


# Magnitude-standardised resolution using differences of study-level ratios, positive = more residual immune signal.
pairs = [("Cytotoxic", "Stress"), ("IFN", "Stress"), ("Tcell", "Keratin"), ("Effector", "Keratin")]
rows = []
for k, t in s.items():
    for r in ["Residual", "Concurrent"]:
        Y = t[r].dropna()
        B = t["Initial"].loc[Y.index]
        if not len(Y):
            continue
        for a, b in pairs:
            mu = Y.mean() / B.mean()
            infl = (Y - B * mu) / B.mean()
            contrast = mu[a] - mu[b]
            se = st.sem(infl[a] - infl[b])
            h = st.t.ppf(0.975, len(Y) - 1) * se
            rows.append(
                dict(
                    study="GSE" + k,
                    program=a + " vs " + b,
                    reference=r,
                    n=len(Y),
                    base1=B[a].mean(),
                    base2=B[b].mean(),
                    ratio1=mu[a],
                    ratio2=mu[b],
                    beta=contrast,
                    lo=contrast - h,
                    hi=contrast + h,
                    p=st.t.sf(abs(contrast / se), len(Y) - 1) * 2,
                )
            )
R = save("Course_fractions", rows)
pool = save(
    "Course_scaled",
    [
        dict(contrast=k, studies=len(g), participants=g.n.sum(), **tt(g.beta))
        for k, g in R[R.reference == "Residual"].groupby("program")
    ],
)
print(pool.to_string(index=False))
raw = pd.read_pickle(D.parents[1] / "regional_validation/follow/private/skin.pkl")
reg = []
high = []
persist = []
for k, w in [("117239", 12), ("130588", 16)]:
    d = raw[k]
    z = V[k]
    w1 = 1 if k == "117239" else 4
    select = lambda df, w: df[~df.ref & (df.week == w)]
    f = select(d, 0).set_index("donor_id")
    h = select(d, w).set_index("donor_id")
    t = (
        f[["clinical", "treatment_raw"]]
        .rename(columns={"clinical": "start"})
        .join(h.clinical)
        .dropna()
    )
    t["improved"] = 1 - t.clinical / t.start
    for j in [w1, w]:
        a = select(z, 0).set_index("who")
        b = select(z, j).set_index("who")
        ids = t.index.intersection(a.index).intersection(b.index)
        dd = t.loc[ids]
        X = pd.get_dummies(dd.treatment_raw, drop_first=True, dtype=float)
        X["severity"] = dd.start
        for m in labels:
            x = X.copy()
            x["initial"] = a.loc[ids, m]
            x["fall"] = a.loc[ids, m] - b.loc[ids, m]
            reg.append(
                dict(
                    study="GSE" + k,
                    stage="Early" if j == w1 else "Concurrent",
                    week=j,
                    program=m,
                    **mod(dd.improved, x, "fall"),
                )
            )
        if j == w:
            idx = s[k]["Initial"].index.intersection(dd.index)
            x = dd.loc[idx]
            threshold = 0.75
            ids = x.index[x.improved >= threshold]
            if len(ids) >= 8:
                ts = s[k]
                for typ in ["Residual", "Change"]:
                    z0 = ts[typ].loc[ids, labels].copy()
                    for a, b in pairs:
                        z0[a + " vs " + b] = z0[a] - z0[b]
                    for m, v in z0.items():
                        high.append(dict(study="GSE" + k, stage=typ, program=m, **tt(v)))
R = save("Course_severity", reg)
T = save("Course_responders", high)
print(R[R.q < 0.1].to_string(index=False))
print(T[T.q < 0.1].to_string(index=False))

a = pd.read_table(P / "Course_speed.tsv").query("week==4")
a1 = save(
    "Course_week4",
    [
        dict(
            program=label,
            studies=len(v),
            participants=v.n.sum(),
            early=v.early.mean(),
            late=v.late.mean(),
            **tt(v.beta),
        )
        for label, v in a.groupby("program")
    ],
)
print(a1[a1.q < 0.1].to_string(index=False))
