from base import *
from scipy import stats as st

s = (
    rd(R / "clinical_validation/clinical/public/Markers.tsv")
    .set_index("panel")
    .genes.str.split(", ")
    .to_dict()
)
d = pd.read_pickle(C / "all.pkl")
order = "Gut Skin PsO AD AD2 Airway Lung Synovium Renal Kidney".split()
studies = [
    "100833",
    "201827",
    "121212",
    "121212",
    "157194",
    "64913",
    "151052",
    "153015",
    "32591",
    "200306",
]
ab = ["Gut", "PsO 1", "PsO 2", "AD 1", "AD 2", "Airway", "Lung", "Joint", "LN 1", "LN 2"]
seed = np.random.default_rng(157194)
parts = {}
table = []
details = []
anchors = []
coverage = []


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


for k, accession, name in zip(order, studies, ab):
    m, x = d[k]
    assert m.index.equals(x.index)
    keys = ["Local", "IFNpair", "NeutrophilPair", "S100", "Early", "Tcell"]
    y = {}
    for b in keys:
        gen = [a for a in s[b] if a in x and x[a].std() > 0]
        v = x[gen].groupby(m.site).transform(z) if k in ["Renal", "Kidney"] else z(x[gen])
        y[b] = z(v.mean(1))
        coverage.append(dict(cohort=name, study="GSE" + accession, program=b, genes=", ".join(gen)))
    t = pd.DataFrame(y)
    t["Input"] = t.NeutrophilPair - t.IFNpair
    t["Output"] = t.S100 - t.Tcell
    t["Effector"] = z(t[["S100", "Early", "Tcell"]].mean(axis=1))
    t = t.join(m[["site", "who"]])
    if k == "Gut":
        t = t.groupby(["who", "site"]).mean(numeric_only=True).reset_index()
    iq = t.drop(columns=["site", "who"])
    if k == "Lung":
        h = iq.groupby(t.who).mean()
        j = iq - iq.groupby(t.who).transform("mean")
    else:
        a, b = [h.set_index("who").drop(columns="site").sort_index() for _, h in t.groupby("site")]
        assert a.index.equals(b.index)
        h = (a + b) / 2
        j = a - b
    for level, g in [("Regional", j), ("Mean", h)]:
        for x1, y1 in [
            ("Local", "S100"),
            ("Local", "Early"),
            ("Local", "Tcell"),
            ("Local", "Effector"),
            ("Input", "Output"),
            ("Input", "S100"),
            ("Input", "Tcell"),
        ]:
            info = dict(
                cohort=name,
                study="GSE" + accession,
                n=h.shape[0],
                samples=len(m),
                level=level,
                marker=x1,
                program=y1,
            )
            if k == "Lung" and level == "Regional":
                rs = np.array([st.pearsonr(l[x1], l[y1]).statistic for _, l in g.groupby(t.who)])
                vals = np.arctanh(rs)
                u = st.ttest_1samp(vals, 0)
                lo, hi = np.tanh(u.confidence_interval())
                b1 = np.tanh(vals.mean())
                p = u.pvalue
                se = st.sem(vals)
            else:
                r = st.pearsonr(g[x1], g[y1])
                lo, hi = r.confidence_interval()
                b1 = r.statistic
                p = r.pvalue
                se = 1 / np.sqrt(len(g) - 3)
            table.append(dict(**info, r=b1, lo=lo, hi=hi, p=p, se_z=se))
    parts[k] = (j, h)
out = pd.DataFrame(table)
out["q"] = st.false_discovery_control(out.p)
out.to_csv(O / "Regional_coupling.tsv", sep="\t", index=False)
pd.DataFrame(coverage).to_csv(O / "Programs.tsv", sep="\t", index=False)
pd.to_pickle(parts, C / "parts.pkl")
print(
    out.query('level=="Regional"')
    .pivot(index="cohort", columns=["marker", "program"], values="r")
    .round(2)
)
print(
    out.query('level=="Regional"')
    .pivot(index="cohort", columns=["marker", "program"], values="q")
    .round(3)
)
print(
    out.query('level=="Mean"')
    .pivot(index="cohort", columns=["marker", "program"], values="r")
    .round(2)
)
