from utilities import *

a["uc"] = a.dx.eq("UC").astype(int)
v["uc"] = v.dx.eq("UC").astype(int)
a["bloodlow"] = a.low.astype(int)
a["localhigh"] = a.high.astype(int)


def tabulate():
    rows = []
    groups = []
    summary = []
    for k, t in q.items():
        labels = np.select(
            [t.high & t.low, t.high, ~t.low], ["Local", "Dual", "Circulating"], default="Lower"
        )
        for n in ["Lower", "Local", "Circulating", "Dual"]:
            count = sum(labels == n)
            ci = st.binomtest(count, len(t)).proportion_ci()
            g = t.loc[labels == n]
            groups.append(
                dict(
                    study=k,
                    phenotype=n,
                    n=count,
                    total=len(t),
                    share=count / len(t),
                    lo=ci.low,
                    hi=ci.high,
                    local=g.l.mean(),
                    blood=g.b.mean(),
                    effector=g.eff.mean(),
                )
            )
    for dx, d, c in strata(a):
        for k, g in d.groupby("class"):
            ci = st.t.interval(0.95, len(g) - 1, loc=g.injury.mean(), scale=st.sem(g.injury))
            summary.append(
                dict(
                    diagnosis=dx,
                    profile=k,
                    n=len(g),
                    mean=g.injury.mean(),
                    median=g.injury.median(),
                    lo=ci[0],
                    hi=ci[1],
                    resection=int(g.resected.sum()),
                    age=g.age.mean(),
                    women=int(g.female.sum()),
                    ipss=g.IPSS.mean(),
                )
            )
        for gname, b, x in [
            ("Local vs lower", d.low, "localhigh"),
            ("Dual vs circulating", ~d.low, "localhigh"),
            ("Local vs dual", d.high, "bloodlow"),
        ]:
            for sub, measure in [("All", b), ("Biopsies", b & d.resected.eq(0))]:
                s = fit(d.loc[measure], "injury", x, c)
                if s:
                    rows.append(dict(diagnosis=dx, contrast=gname, material=sub, **s))
    save(groups, "Phenotypes")
    save(summary, "Injury_summary")
    d = save(rows, "Injury_effects", "material")
    print(d.round(3).to_string(index=False))


tabulate()
effects = []
preds = []
weights = []
single = []
factors = []
for source, target in [("CD", "UC"), ("UC", "CD")]:
    tr = a[a.dx == source]
    x = tr[prots].dropna(axis=1, thresh=int(np.ceil(len(tr) * 0.8)))
    pipe = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), Ridge(alpha=len(tr)))
    pipe.fit(x, tr.l)
    for frame in (a, v):
        keep = frame.dx.eq(target)
        frame.loc[keep, "additional"] = pipe.predict(frame.loc[keep, x.columns])
    for j, (g, w) in enumerate(zip(x, pipe[-1].coef_)):
        weights.append(
            dict(
                training=source,
                test=target,
                protein=g,
                weight=w,
                median=tr[g].median(),
                train_n=len(tr),
                measured=tr[g].count(),
                mu=pipe[1].mean_[j],
                sd=pipe[1].scale_[j],
                intercept=pipe[-1].intercept_,
            )
        )
for name, frame in [("Paired", a), ("Holdout", v)]:
    if name == "Holdout":
        frame["low"] = False
        for dx, part in a.groupby("dx"):
            frame.loc[frame.dx == dx, "low"] = frame.loc[frame.dx == dx, "b"].lt(part.b.median())
    for dx, t, c in strata(frame):
        for group, keep in [("All", np.ones(len(t), bool)), ("Low", t.low)]:
            f = t[keep]
            for y in ["l", "injury"] if name == "Paired" else ["injury"]:
                r = fit(f, y, "additional", ["b"] + c, scalex=True)
                if r:
                    effects.append(dict(dataset=name, group=group, diagnosis=dx, outcome=y, **r))
            if name == "Paired":
                i = f.localhigh.to_numpy()
                pred = f.additional.to_numpy()
                n1 = int(i.sum())
                n0 = len(i) - n1
                if n1 > 2 and n0 > 2:
                    s1 = pred[i == 1]
                    s0 = pred[i == 0]
                    X = (s1[:, None] > s0).astype(float) + 0.5 * (s1[:, None] == s0)
                    y1 = rng.integers(n1, size=(3000, n1))
                    y0 = rng.integers(n0, size=(3000, n0))
                    lo, hi = np.quantile(
                        X[y1[:, :, None], y0[:, None, :]].mean((1, 2)), [0.025, 0.975]
                    )
                    preds.append(
                        dict(
                            group=group,
                            diagnosis=dx,
                            n1=n1,
                            n0=n0,
                            auc=X.mean(),
                            lo=lo,
                            hi=hi,
                            p=st.mannwhitneyu(s1, s0).pvalue,
                        )
                    )
            for k in prots:
                if f[k].notna().mean() < 0.8:
                    continue
                r = fit(f, ("l" if name == "Paired" else "injury"), k, ["b"] + c, scalex=True)
                if r:
                    single.append(dict(dataset=name, group=group, diagnosis=dx, protein=k, **r))
for dx, t, c in strata(a):
    for sel, g, x in [
        ("Lower blood", t[t.low], "localhigh"),
        ("High tissue", t[t.high], "bloodlow"),
    ]:
        for k in [
            "female",
            "age",
            "ileal",
            "resected",
            "duration",
            "riskfactor_nicotine",
            "extent",
            "complicated",
        ]:
            if k == "complicated" and dx != "CD":
                continue
            r = fit(g, x, k, [i for i in c if i != k], scalex=k in ["age", "duration"])
            if r:
                factors.append(dict(subset=sel, diagnosis=dx, variable=k, **r))
print(save(factors, "Clinical_features").sort_values("p").head(4).round(4).to_string(index=False))
save(weights, "Protein_weights")
print(save(effects, "Protein_transfer").round(4).to_string(index=False))
print(save(preds, "Classification").round(4).to_string(index=False))
d = save(single, "Protein_screen", ["dataset", "group", "diagnosis"])
print(
    d.query('diagnosis=="Both" and group=="Low"')
    .sort_values("p")
    .head(10)
    .round(4)
    .to_string(index=False)
)
pd.to_pickle((a, v), D / "patients.pkl")
