from measure import *
from scipy import stats
from statsmodels.api import OLS, add_constant

idx = (
    ["Cytotoxic", "Myeloid", "IFN", "Stress", "Effector", "Tcell", "OAS", "MNP"]
    + CM[:3]
    + ["Cytotoxic minus Stress"]
)
subjects = pd.read_pickle(Q / "subjects.pkl")
p0 = pd.read_table(SK / "public/Course_arms.tsv").query('outcome=="Change"')
p0["program"] = p0.program.str.replace(" vs ", " minus ")
p1 = pd.read_table(P / "Recovery_arm.tsv").query('tissue=="Gut"')
p = pd.concat([p0, p1])
p = p[p.program.isin(idx)]
rows = []
for i, g in p.groupby("program"):
    assert len(g) == 6
    t = test(g.beta)
    rows.append(dict(program=i, people=g.n.sum(), positive=int((g.beta > 0).sum()), **t))
print(out(rows, "control").round(4).to_string(index=False))
# Clinical changes within treatment groups.
terms = []
link = []
interaction = []
pairdata = {}
for k, label in [
    ("112366", "Ileal SES-CD"),
    ("92415", "Mayo"),
    ("198520", "DAS28"),
    ("198520", "Synovitis"),
    ("45867", "DAS28"),
    ("172188", "DAS28"),
]:
    x, y = subjects[k]
    d = delta(x, y)
    d.index.name = "who"
    sev = "inflam" if label == "Synovitis" else "severity"
    a = x.reset_index().set_index("who")
    b = y.reset_index().set_index("who")
    if k in ["112366", "92415", "198520"] and label != "Synovitis":
        mask = a.response.isin(["Responder", "Y", "Yes"])
        for group, z in [("Responder", d.loc[mask]), ("Other", d.loc[~mask])]:
            for j in idx:
                if j in z:
                    terms.append(dict(**tag(k), group=group, program=j, **test(z[j])))
        for j in idx:
            if j in d:
                interaction.append(
                    dict(**tag(k), program=j, **diff(d.loc[mask, j], d.loc[~mask, j]))
                )
    ch = (b[sev] - a[sev]).dropna()
    pairdata[(k, label)] = d.join(ch.rename("change"))
    for j in idx:
        if j not in d:
            continue
        z = d.loc[ch.index, j]
        r = stats.pearsonr(ch, z)
        l, h = r.confidence_interval()
        link.append(
            dict(
                **tag(k), endpoint=label, program=j, n=len(z), r=r.statistic, lo=l, hi=h, p=r.pvalue
            )
        )
u = out(terms, "response")
print(
    u.query('program=="Cytotoxic minus IFN" or (q<.05 and program=="Cytotoxic minus Stress")')
    .round(4)
    .to_string(index=False)
)
u = out(interaction, "groups")
print(u[u.q < 0.05].round(4).to_string(index=False))
v = out(link, "clinical")
print(v[(v.q < 0.05)].round(4).to_string(index=False))
pd.to_pickle(pairdata, Q / "clinical.pkl")
# Common active versus placebo contrast, accounting for paired baseline levels.
xout = []
for k in ["112366", "92415", "201827", "69967", "130588", "140684"]:
    u = []
    if k in scores:
        t = scores[k].rename(columns={"week": "visit"}).copy()
        t["arm"] = np.where(t.arm.eq("Placebo"), "Placebo", "Active")
        t["site"] = "skin"
    else:
        t = studies[k]
    for arm in ["Active", "Placebo"]:
        x, y = pair(k, t, visits.get(k, 16 if dx(k) == "AD" else 12), arm)
        if k in scores:
            ids = t[(t.arm == arm) & t.ref & (t.visit == 0)].who
            x = x[x.index.get_level_values("who").isin(ids)]
            y = y.loc[x.index]
        a = add(x[names + ["Stress"]])
        b = add(y[names + ["Stress"]])
        u.append(a.join(b, rsuffix="_post").assign(active=int(arm == "Active")))
    ds = pd.concat(u)
    assert ds.index.is_unique
    for pr in idx:
        t0 = p[(p.study == "GSE" + k) & (p.program == pr)]
        assert len(t0) == 1
        assert t0.n.iat[0] == len(ds)
        assert np.isclose(
            t0.beta.iat[0], (ds[pr + "_post"] - ds[pr]).groupby(ds.active).mean().diff().iloc[-1]
        )
        model = OLS(ds[pr + "_post"], add_constant(ds[[pr, "active"]])).fit(
            cov_type="HC3", use_t=True
        )
        lo, hi = model.conf_int().loc["active"]
        xout.append(
            dict(
                **tag(k),
                program=pr,
                n=len(ds),
                beta=model.params.active,
                se=model.bse.active,
                lo=lo,
                hi=hi,
                p=model.pvalues.active,
            )
        )
xout = out(xout, "adjusted")
rows = []
for i, g in xout.groupby("program"):
    t = test(g.beta)
    rows.append(dict(program=i, people=g.n.sum(), positive=int((g.beta > 0).sum()), **t))
print(out(rows, "adjusted_pool").round(4).to_string(index=False))

# Explore heterogeneity in the placebo-controlled responses in six studies.
from itertools import combinations

fo = []
for pr, h in xout.groupby("program"):
    for a, b in combinations(h.itertuples(index=False), 2):
        # Approximate Welch comparison of independent robust regression coefficients.
        se = np.hypot(a.se, b.se)
        df = se**4 / (a.se**4 / (a.n - 3) + b.se**4 / (b.n - 3))
        eff = a.beta - b.beta
        w = st.t.ppf(0.975, df) * se
        fo.append(
            dict(
                first=a.study,
                second=b.study,
                program=pr,
                n=a.n + b.n,
                beta=eff,
                se=se,
                df=df,
                lo=eff - w,
                hi=eff + w,
                p=2 * st.t.sf(abs(eff / se), df),
            )
        )
f = out(fo, "trial_pairs")
print(f.query("q<.06").round(5).to_string(index=False))
# Complete-case longitudinal comparisons within the active induction and maintenance arms.
long = []
for k in ["112366", "201827"]:
    if k == "112366":
        t = studies[k]
        u = t[(t.arm == "Active") & t.maint.isin(["Ust8W", "Ust12W"])]
        vs = [0, 8, 44]
    else:
        t = scores[k].rename(columns={"week": "visit"})
        u = t[(t.arm == "Secukinumab") & (~t.ref)]
        vs = [0, 12, 52]
    u = u[u.visit.isin(vs)]
    z = u[u.who.isin(u.groupby("who").size().pipe(lambda x: x[x == 3]).index)]
    a = [add(z[z.visit == j].set_index("who")[names + ["Stress"]]) for j in vs]
    for j in range(3):
        for c in idx:
            long.append(
                dict(study="GSE" + k, visit=vs[j], program=c, measure="Level", **test(a[j][c]))
            )
    for j in [1, 2]:
        for c in idx:
            long.append(
                dict(
                    study="GSE" + k,
                    visit=vs[j],
                    program=c,
                    measure="Change",
                    **test((a[j] - a[0])[c]),
                )
            )
w = out(long, "long", "measure")
print(
    w.query('program=="Cytotoxic minus IFN" and measure=="Change"').round(4).to_string(index=False)
)
