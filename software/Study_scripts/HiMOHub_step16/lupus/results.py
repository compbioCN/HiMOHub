from bulk import *
import statsmodels.api as sm


def save(rows, fn):
    d = pd.DataFrame(rows)
    if "p" in d:
        d["q"] = st.false_discovery_control(d.p)
    d.to_csv(H / (fn + ".tsv"), sep="\t", index=False, float_format="%.11g")
    return d


def ls(y, X, grp=None):
    model = sm.OLS(y, np.column_stack(X)).fit(
        cov_type="HC3" if grp is None else "cluster",
        cov_kwds={} if grp is None else dict(groups=grp),
        use_t=True,
    )
    k = (
        model.conf_int()[0]
        if isinstance(model.conf_int(), np.ndarray)
        else model.conf_int().iloc[0].values
    )
    return dict(
        n=len(y), beta=np.array(model.params)[0], lo=k[0], hi=k[1], p=np.array(model.pvalues)[0]
    )


def baseline():
    z = (
        meta(88884)
        .reset_index(drop=True)
        .join(pd.read_pickle(H / "tmp_scores88884.pkl"))
        .query("group=='SLE'")
        .copy()
    )
    assert z.subject_id.is_unique
    for k, src in [
        ("SLEDAI", "sledai_at_baseline"),
        ("DNA", "antidsdna_at_baseline"),
        ("C3", "c3_at_baseline"),
        ("C4", "c4_at_baseline"),
        ("age", "age_at_baseline"),
    ]:
        z[k] = pd.to_numeric(z[src], errors="coerce")
    return z


def patient():
    a = []
    m = []
    g = []
    for name, z in baseline().groupby("batch"):
        z["race"] = z.race.where(
            z.race.isin(["white", "afr_amer", "amer_ind_ak_native"]), "remaining"
        )
        for feature in ["Balance", "STAT1"]:
            for drug in ["SLEDAI", "DNA", "C3", "C4"]:
                w = z.dropna(subset=[drug, "age"]).copy()
                r, p = st.spearmanr(w[drug], w[feature])
                a.append(dict(trial=name, feature=feature, clinical=drug, n=len(w), r=r, p=p))
                # standardised ranks and HC3 variance.
                xx = st.zscore(w[feature].rank())
                yy = st.zscore(w[drug].rank())
                vx = st.zscore(w["STAT1" if feature == "Balance" else "Balance"].rank())
                x = [
                    xx,
                    vx,
                    np.ones(len(w)),
                    w.age,
                    *pd.get_dummies(w[["sex", "race"]], drop_first=True, dtype=float).values.T,
                ]
                m.append(dict(trial=name, feature=feature, clinical=drug, **ls(yy, x)))
                if feature == "Balance":
                    m.append(
                        dict(
                            trial=name,
                            feature="Difference",
                            clinical=drug,
                            **ls(yy, [(xx - vx) / 2, (xx + vx) / 2, *x[2:]]),
                        )
                    )
        v = z[
            z.c3base.isin(["N", "L", "H"])
            & z.c4base.isin(["N", "L", "H"])
            & z.adna_at_baseline.str.endswith(("Positive", "Negative"))
        ].copy()
        v["positive"] = v.adna_at_baseline.str.endswith("Positive").astype(int)
        v["low"] = ((v.c3base == "L") | (v.c4base == "L")).astype(int)
        for (pos, low), b in v.groupby(["positive", "low"]):
            for feature in ["Balance", "STAT1", "MAIT", "Treg"]:
                y = st.zscore(z[feature].values)[z.index.get_indexer(b.index)]
                lo, hi = st.t.interval(0.95, len(y) - 1, loc=y.mean(), scale=st.sem(y))
                g.append(
                    dict(
                        trial=name,
                        feature=feature,
                        positive=pos,
                        low=low,
                        n=len(y),
                        mean=y.mean(),
                        lo=lo,
                        hi=hi,
                    )
                )
    print(save(a, "baseline").round(4).to_string(index=False))
    print(save(m, "adjusted").round(4).to_string(index=False))
    save(g, "joint")


def trial():
    result = []
    schedule = []
    for id in [88885, 88886]:
        z = meta(id).reset_index(drop=True).join(pd.read_pickle(H / f"tmp_scores{id}.pkl"))
        assert (z.groupby("subject_id").treatment.nunique() == 1).all()
        for key in ["STAT1", "Balance"]:
            v = z.pivot(index="subject_id", columns="time", values=key).join(
                z.groupby("subject_id").treatment.first()
            )
            for visit in ["week16", "week52"]:
                w = v.dropna(subset=["baseline", visit])
                for trt in ["pooled", "LY 120 mg Q2W", "LY 120 mg Q4W"]:
                    t = w if trt == "pooled" else w[w.treatment.isin(["Placebo", trt])]
                    active = t.treatment.ne("Placebo").astype(float)
                    fit = ls(t[visit] - t.baseline, [active, np.ones(len(t)), t.baseline])
                    (result if trt == "pooled" else schedule).append(
                        dict(
                            id=id,
                            key=key,
                            visit=visit,
                            drug=trt,
                            treated=int(sum(active)),
                            ref=int(sum(1 - active)),
                            **fit,
                        )
                    )
    print(save(result, "trial").round(4).to_string(index=False))
    save(schedule, "dosing")


def longitudinal():
    r = []
    for id in [121239, 72326]:
        z = pd.read_pickle(H / f"tmp_scores{id}.pkl")
        z = z[z.groupby("pair").pair.transform("size").gt(1)].copy()
        v = z.select_dtypes("number")
        v = v - v.groupby("pair").transform("mean")
        for y in ["STAT1", "Balance", "Treg", "MAIT"]:
            r.append(
                dict(id=id, key=y, persons=z.pair.nunique(), **ls(v[y], [v.SLEDAI / 4], z.pair))
            )
    print(save(r, "activity").round(4).to_string(index=False))


def single():
    z = pd.read_pickle(H / "tmp_data.pkl")
    r = []
    corr = []
    specific = []
    for key in ["STAT1", "balance"]:
        u = z.pivot(index="pair", columns="state", values=key)[["flare", "treated"]].dropna()
        diff = u.treated - u.flare
        stat = st.ttest_1samp(diff, 0)
        lo, hi = stat.confidence_interval()
        r.append(
            dict(
                key=key,
                n=len(u),
                change=diff.mean(),
                positive=(diff > 0).sum(),
                lo=lo,
                hi=hi,
                p=stat.pvalue,
                wilcoxon=st.wilcoxon(diff).pvalue,
            )
        )
    for state, v in z.groupby("state", observed=True):
        for key in ["balance", "regfreq", "maitfreq", "source_balance"]:
            stat = st.pearsonr(v.STAT1, v[key])
            lo, hi = stat.confidence_interval()
            corr.append(
                dict(state=state, key=key, n=len(v), r=stat.statistic, lo=lo, hi=hi, p=stat.pvalue)
            )
    for state in ["na", "managed"]:
        v = z[z.state.eq(state)].copy()
        if state == "na":
            v = v.loc[v.ethnicity.ne("Hispanic or Latin")].copy()
        X = pd.get_dummies(
            v[["Processing_Cohort", "ethnicity", "sex"]].astype(str), drop_first=True, dtype=float
        )
        for key in ["balance", "regfreq", "maitfreq", "source_balance"]:
            specific.append(
                dict(
                    state=state,
                    key=key,
                    **ls(
                        v[key],
                        [
                            st.zscore(v.STAT1),
                            np.ones(len(v)),
                            v.age_num.astype(float),
                            np.log2(v["T"]),
                            *X.values.T,
                        ],
                    ),
                )
            )
    print(save(r, "pairs").round(5).to_string(index=False))
    save(corr, "states")
    print(save(specific, "managed").round(4).to_string(index=False))


if __name__ == "__main__":
    patient()
    trial()
    longitudinal()
    single()
