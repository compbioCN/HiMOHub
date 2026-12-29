"""Paired trial and drug-stratified clinical sensitivity analyses on skin bulk profiles."""

from base import *
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from validate import cross, evaluate

src = rootdir / "cohort_inventory/therapy"
pa = rootdir / "bulk_contrasts/atlas"


def skin():
    groups = {
        "GSE201827_Secukinumab_84": "Sec12",
        "GSE201827_Secukinumab_364": "Sec52",
        "GSE201827_Placebo_84": "Pla12",
        "GSE268958_Brodalumab_84": "Bro12",
        "GSE268958_Brodalumab_28": "Bro4",
        "A823_dupilumab_four_biopsies": "Dup3",
        "A823_cyclosporine_four_biopsies": "Cyc3",
    }
    a = load(src / "series_pairs.tsv")
    b = load(src / "recovery_scores.tsv.gz")
    a = a[a.series.isin(groups)].copy()
    b = b[b.series.isin(groups) & b.program.isin(["SK1", "SK2", "SK3", "SK4"])].copy()
    d = b.merge(a, on=["series", "pair"], validate="m:1", suffixes=("", "_id"))
    assert len(d) == len(b)
    d["group"] = d.series.map(groups)
    assert (d.groupby(["program", "L0_id", "N0_id"])[["L0", "N0"]].nunique() == 1).all().all()
    d["person"] = d.groupby(["L0_id", "N0_id"]).ngroup()
    for k, v in {
        "dL": d.Lt - d.L0,
        "dN": d.Nt - d.N0,
        "gap": d.Lt - d.Nt,
        "start": d.L0 - d.N0,
        "vs_base": d.Lt - d.N0,
        "vs_healthy": d.Lt - d.ref_median,
        "interaction": (d.Lt - d.L0) - (d.Nt - d.N0),
    }.items():
        d[k] = v
    d["switch"] = np.where(d.gap.isna(), np.nan, ((d.vs_base <= 0) & (d.gap > 0)).astype(int))
    d["reverse"] = np.where(d.gap.isna(), np.nan, ((d.vs_base > 0) & (d.gap <= 0)).astype(int))
    save(d.drop(columns=[c for c in d if c.endswith("_id")] + ["pair"]), "skin")
    res = []
    for k, g in d.groupby("program"):
        for measure in ["dL", "dN", "interaction", "gap", "vs_base", "vs_healthy"]:
            u, v = [g[g.group == w][measure] for w in ["Sec12", "Pla12"]]
            assert len(u) == 33 and len(v) == 22 and np.isfinite([u.sum(), v.sum()]).all()
            r = ss.ttest_ind(u, v, equal_var=False)
            res.append(
                [
                    k,
                    measure,
                    len(u),
                    len(v),
                    u.mean(),
                    v.mean(),
                    u.mean() - v.mean(),
                    *r.confidence_interval(),
                    r.pvalue,
                ]
            )
    q = pd.DataFrame(
        res, columns=["program", "measure", "n1", "n2", "sec", "pla", "delta", "lo", "hi", "p"]
    )
    q["q"] = ss.false_discovery_control(q.p)
    print(q[q.program == "SK1"])
    save(q, "interaction")
    d = d[d.program == "SK1"].copy()
    assert d.dropna(subset=["person"]).shape[0] == len(d)
    print(
        d.groupby("group")[
            [
                "L0",
                "N0",
                "Lt",
                "Nt",
                "dL",
                "dN",
                "gap",
                "vs_base",
                "vs_healthy",
                "switch",
                "reverse",
            ]
        ]
        .mean()
        .round(2)
        .to_string()
    )
    a = d[d.group.str.startswith("Sec")].copy()
    assert not a.duplicated(["person", "group"]).any()
    x = a.pivot(index="person", columns="group", values="switch")
    assert pd.crosstab(x.Sec12, x.Sec52).values.tolist() == [[6, 4], [9, 8]]
    tr = x.dropna().groupby(["Sec12", "Sec52"]).size().reset_index(name="n")
    save(tr, "transition")
    prior = load(src / "both_panels.tsv")
    prior = prior[(prior.family == "switch") & prior.program.isin(["SK1", "SK2", "SK3", "SK4"])]
    save(prior, "switch_archive")
    p = ss.fisher_exact([[20, 13], [0, 22]]).pvalue
    assert abs(p - prior[prior.program == "SK1"].p.iloc[0]) < 1e-12
    pop = a.groupby("person")[["L0", "N0"]].first().copy()
    assert len(pop) == 36
    stats = []
    weights = []
    for k in ["Sec12", "Sec52"]:
        var = a[a.group == k].set_index("person")
        assert var.index.is_unique
        target = pop.index.isin(var.index)
        fitted = make_pipeline(StandardScaler(), LogisticRegression()).fit(pop, target)
        probs = pd.Series(fitted.predict_proba(pop)[:, 1], index=pop.index)
        for h in pop.index:
            weights.append([k, h, h in var.index, probs[h]])
        for sample, wt in [
            ("Available", np.ones(len(var))),
            ("Both visits", var.index.isin(x.dropna().index).astype(float)),
            ("Weighted", 1 / probs[var.index].values),
        ]:
            for feature in ["gap", "dL", "dN", "switch"]:
                stats.append(
                    [
                        k,
                        sample,
                        feature,
                        sum(wt > 0),
                        wt.sum() ** 2 / (wt @ wt),
                        np.average(var[feature], weights=wt),
                    ]
                )
    save(
        pd.DataFrame(stats, columns=["arm", "subset", "feature", "n", "effective", "estimate"]),
        "missing",
    )
    save(pd.DataFrame(weights, columns=["arm", "person", "observed", "probability"]), "weights")
    # Verify separate source analysis denominators relative to sample IDs. Separate scoring backgrounds.
    m = load(src / "members.tsv")
    for group, model in [("Sec12", "A1073"), ("Pla12", "A1074")]:
        b = d[d.group == group]
        use = m[m.model == model]
        print(
            model, group, len(b), len(use), b.L0_id.isin(use.sid).sum(), b.Lt_id.isin(use.sid).sum()
        )
        z = use.pivot(index="pair", columns="arm", values="sid")
        assert set(zip(b.L0_id, b.Lt_id)).issubset(set(zip(z.control, z.case)))
    ranges = []
    for k, g in d[~d.group.str.startswith("Bro")].groupby("group"):
        for margin in np.arange(0, 20.01, 0.25):
            yes = ((g.vs_base <= -margin) & (g.gap > margin)).sum()
            ci = ss.binomtest(yes, len(g)).proportion_ci()
            ranges.append([k, margin, len(g), yes, yes / len(g), ci.low, ci.high])
    save(
        pd.DataFrame(ranges, columns=["group", "margin", "n", "switch", "rate", "low", "high"]),
        "margins",
    )


def clinical():
    c = load(pa / "skin_blood.tsv")
    s = c[c.program == "IFN"].copy()
    s["row"] = s.groupby("token").ngroup()
    assert (
        len(s) == 120
        and s.groupby("row").drug.nunique().eq(1).all()
        and not s.duplicated(["row", "week"]).any()
    )
    s["pasi"] = 100 * s.improvement
    save(s.drop(columns="token"), "psort")
    save(load(pa / "paired_cor.tsv"), "psort_corr")
    outd = s.pivot(index="row", columns="week", values=["pasi", "skin", "blood"])
    outd.columns = [f"{k}{i}" for k, i in outd]
    outd["drug"] = s.groupby("row").drug.first().eq("adalimumab").astype(int)
    outd["center"] = "Only"
    jobs = {
        "Covariates": ["drug"],
        "Week 1 IFN": ["drug", "skin1", "blood1"],
        "Week 1 PASI": ["drug", "pasi1"],
        "Both": ["drug", "skin1", "blood1", "pasi1"],
    }
    outd = outd.reset_index()
    o = cross("PSORT", outd, "pasi12", "person", jobs)
    save(o, "psort_predict")
    a = evaluate(o, outd, "PSORT", "pasi12", "person")
    a = a[a.subset == "All"]
    print(a)
    save(a, "psort_perf")


if __name__ == "__main__":
    skin()
    clinical()
