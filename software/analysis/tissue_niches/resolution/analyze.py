from pathlib import Path
from itertools import combinations
import pandas as pd, numpy as np, scipy.stats as st

D = Path(__file__).resolve().parent
P = D / "public"
Q = D / "private"
s = pd.read_pickle(Q / "scores.pkl")
labels = list(s["201827"].columns[4:])


def save(name, rows, by=None):
    t = pd.DataFrame(rows)
    if "p" in t:
        if by:
            t["q"] = t.groupby(by).p.transform(st.false_discovery_control)
        else:
            t["q"] = st.false_discovery_control(t.p)
    t.to_csv(P / (name + ".tsv"), sep="\t", index=False, float_format="%.9g")
    return t


def test(d):
    r = st.ttest_1samp(d, 0)
    l, h = r.confidence_interval()
    return dict(n=len(d), beta=d.mean(), se=st.sem(d), lo=l, hi=h, p=r.pvalue)


def compare(a, b):
    t = st.ttest_ind(a, b, equal_var=False)
    l, h = t.confidence_interval()
    return dict(
        n=len(a) + len(b), beta=a.mean() - b.mean(), se=t._standard_error, lo=l, hi=h, p=t.pvalue
    )


short = labels[:4] + ["Keratin", "MNP", "Effector", "Tcell", "OAS"]
pairs = [
    ("Cytotoxic", "Stress"),
    ("IFN", "Stress"),
    ("Myeloid", "Stress"),
    ("Cytotoxic", "Myeloid"),
    ("Cytotoxic", "IFN"),
    ("IFN", "Myeloid"),
    ("Tcell", "Effector"),
    ("Effector", "Keratin"),
    ("Tcell", "Keratin"),
    ("OAS", "Keratin"),
    ("MNP", "Keratin"),
]


def deriv(d):
    z = d.copy()
    for a, b in pairs:
        z[a + " vs " + b] = d[a] - d[b]
    return z


def labs(k, w):
    return dict(study="GSE" + k, disease="AD" if k in ["130588", "140684"] else "PsO", week=w)


cases = {}
profile = []
terms = []
samples = []
armtest = []
long = []
slope = []
for k, t0 in s.items():
    w0 = 16 if k in ["130588", "140684"] else 12
    deltas = {}
    for condition, t in t0.groupby(t0.arm.eq("Placebo")):
        z = t.pivot(index="who", columns=["ref", "week"], values=labels)
        get = lambda r, w: z.xs((bool(r), w), level=(1, 2), axis=1)
        i = (
            get(0, 0)
            .dropna()
            .index.intersection(get(1, 0).dropna().index)
            .intersection(get(0, w0).dropna().index)
        )
        if len(i) < 3:
            continue
        arm = "Placebo" if condition else "Treated"
        spec = {**labs(k, w0), "arm": arm}
        S = get(0, 0).loc[i]
        T = get(0, w0).loc[i]
        B = get(1, 0).loc[i]
        R = get(1, w0).loc[i] if w0 in t[t.ref].week.to_list() else T * np.nan
        D0 = S - B
        D1 = T - B
        L1 = T - R
        E = T - S
        E2 = L1 - D0
        samples.append(
            dict(
                **spec,
                n=len(i),
                current=len(L1.dropna()),
                agents=" | ".join(sorted(t.arm.unique())),
            )
        )
        vals = {
            "Initial": D0,
            "Residual": D1,
            "Change": E,
            "Concurrent": L1,
            "Regional change": E2,
            "Reference change": R - B,
        }
        if not condition:
            cases[k] = vals
        deltas[arm] = vals
        for kind, grid in vals.items():
            if len(grid.dropna()) < 4:
                continue
            for m, b in deriv(grid.dropna()).items():
                terms.append(dict(**spec, outcome=kind, program=m, **test(b)))
        for wk in sorted(t[t.ref.eq(False)].week.unique()):
            if wk > w0:
                continue
            U = get(0, wk).loc[i].dropna()
            Z = U - B.loc[U.index]
            if len(Z) < 4:
                continue
            for m, b in Z.items():
                profile.append(dict(**labs(k, wk), arm=arm, program=m, **test(b)))
            if wk > 0 and wk < w0 and not condition:
                # Positive estimates indicate less decline in the first than second program.
                for m, b in deriv((U - S.loc[U.index]) / wk).items():
                    e = deriv((T.loc[U.index] - U) / (w0 - wk))[m]
                    a = b - e
                    slope.append(
                        dict(**labs(k, wk), program=m, early=b.mean(), late=e.mean(), **test(a))
                    )
        if k == "201827" and not condition:
            J = deriv((get(0, 52) - get(1, 52)).loc[i])
            M = J.dropna().index.intersection(L1.dropna().index)
            assert len(M) == 27
            for wk, grid in [(0, D0), (12, L1), (52, get(0, 52) - get(1, 52))]:
                z1 = deriv(grid.loc[M])
                for m, b in z1.items():
                    long.append(dict(**labs(k, wk), program=m, **test(b)))
            for m, b in (J.loc[M] - deriv(L1.loc[M])).items():
                long.append(dict(**labs(k, "52 vs 12"), program=m, **test(b)))
    if len(deltas) > 1:
        for kind in ["Change", "Regional change", "Reference change"]:
            a, b = [deriv(deltas[c][kind].dropna()) for c in ["Treated", "Placebo"]]
            if min(len(a), len(b)) < 3:
                continue
            for j in a:
                armtest.append(dict(**labs(k, w0), outcome=kind, program=j, **compare(a[j], b[j])))
pd.to_pickle(cases, Q / "endpoints.pkl")
cov = save("Course_counts", samples)
pr = save("Course_profiles", profile)
term = save("Course_contrasts", terms, ["outcome", "arm"])
arms = save("Course_arms", armtest, "outcome")
lg = save("Course_long", long)
sl = save("Course_speed", slope)


def meta(d):
    # Source mean and nonparametric between-source standard error, plus inverse variance summaries.
    rows = []
    for (h, j), g in d.groupby(["outcome", "program"]):
        if len(g) < 3:
            continue
        w = 1 / g.se**2
        mu = w @ g.beta / w.sum()
        se = 1 / w.sum() ** 0.5
        v = max(0, 1 - (len(g) - 1) / (((g.beta - mu) ** 2) @ w))
        r = test(g.beta)
        rows.append(
            dict(
                outcome=h,
                program=j,
                studies=len(g),
                n=g.n.sum(),
                same=int((np.sign(g.beta) == np.sign(r["beta"])).sum()),
                **{a: b for a, b in r.items() if a != "n"},
                iv=mu,
                iv_lo=mu - 1.96 * se,
                iv_hi=mu + 1.96 * se,
                iv_p=2 * st.norm.sf(abs(mu / se)),
                I2=v,
            )
        )
    a = pd.DataFrame(rows)
    a["iv_q"] = a.groupby("outcome").iv_p.transform(st.false_discovery_control)
    return a


v = save("Course_average", meta(term.query("arm=='Treated'")), "outcome")
w = save("Course_interaction", meta(arms), "outcome")
print(cov)
print(
    v.query("outcome=='Change' or (outcome=='Concurrent' and iv_q<.10)")
    .round(3)
    .to_string(index=False)
)
print(w.query("iv_q<.10 or q<.10").round(3).to_string(index=False))
print(lg.query("week==52").round(3).to_string(index=False))
