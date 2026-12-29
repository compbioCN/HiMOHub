from derive import *

lab = ["Joint", "IFN", "Residual"]


def proxy(v, base):
    W = read(P / "weights.tsv").set_index("feature").loc[features, ["rna_T", "rna_M"]].values
    y = v[[k for k in genes if k in v]]

    def Z(z):
        m = z.loc[base]
        return (z - m.mean()) / m.std().replace(0, 1)

    x = Z(score(Z(y), {k: panels[k] for k in features}))
    a = Z(pd.DataFrame(x.values @ W, index=y.index))
    t = pd.DataFrame({"Joint": a.mean(axis=1), "IFN": x.IFN})
    t = Z(t)
    t["Residual"] = t.Joint - np.cov(t.loc[base, ["Joint", "IFN"]].values.T)[0, 1] * t.IFN
    return v.join(Z(t))


def coeff(y, X, key, cluster=None):
    if cluster is None:
        f = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
    else:
        f = sm.OLS(y, X).fit(cov_type="cluster", cov_kwds={"groups": cluster}, use_t=True)
    return dict(
        n=len(y),
        estimate=f.params[key],
        lo=f.conf_int().at[key, 0],
        hi=f.conf_int().at[key, 1],
        p=f.pvalues[key],
    )


def baseline():
    a = pd.read_pickle("array88884.pkl")
    assert a.person.is_unique
    rows = []
    qnt = []
    for i, (batch, t) in enumerate(a.groupby("batch")):
        v = proxy(t, t.index)
        print(i + 1, batch, "n", len(t), "IFN correlation", v.Joint.corr(v.IFN))
        v["race"] = v.race.where(v.race.isin(["white", "afr_amer", "amer_ind_ak_native"]), "other")
        for y, tag in zip(["sledai", "antidsdna", "c3", "c4"], ["SLEDAI", "DNA", "C3", "C4"]):
            w = v.copy()
            w["age"] = pd.to_numeric(w.age_at_baseline, errors="coerce")
            w["Y"] = pd.to_numeric(w[y + "_at_baseline"], errors="coerce")
            w = w.dropna(subset=["Y", "age"])
            z = scale(w[lab + ["Y"]].rank())
            c = pd.get_dummies(w[["age", "race", "sex"]], drop_first=True, dtype=float)
            for model, x in [
                ("Joint", ["Joint"]),
                ("IFN", ["IFN"]),
                ("Residual", ["Residual", "IFN"]),
            ]:
                rows.append(
                    dict(
                        trial=i + 1,
                        measure=tag,
                        model=model,
                        **coeff(z.Y, sm.add_constant(c.join(z[x])), model),
                    )
                )
            if tag in ["C3", "C4", "DNA", "SLEDAI"]:
                for j, u in w.groupby(pd.qcut(w.Joint, 4, labels=False)):
                    qnt.append(
                        dict(
                            trial=i + 1,
                            measure=tag,
                            quartile=j + 1,
                            n=len(u),
                            median=u.Y.median(),
                            q1=u.Y.quantile(0.25),
                            q3=u.Y.quantile(0.75),
                            mean=u.Y.mean(),
                            se=st.sem(u.Y),
                        )
                    )
    save(qnt, "quartile")
    print(save(rows, "baseline", True).round(4).to_string(index=False))


def longitudinal():
    rows = []
    ar = []
    detail = []
    sys.path.insert(0, str(L))
    from bulk import meta

    for num in [121239, 72326]:
        t = pd.read_pickle(f"array{num}.pkl")
        if num == 72326:
            u = meta(num).query("group=='SLE'").reset_index(drop=True)
            assert np.array_equal(t.sledai.values, u.sledai.astype(float).values)
            for k in [
                "cs daily dose",
                "lympho percent",
                "neutro percent",
                "leukocytes",
                "crp",
                "24h proteinuria",
                "albumin",
                "a-dsdna antibodies",
            ]:
                t[k] = pd.to_numeric(u[k], errors="coerce")
            for k in ["renal", "low c3", "low c4", "hemato", "skin", "joints"]:
                t[k] = u[k].map({"N": 0, "Y": 1})
        else:
            u = meta(num)
            u = u[u["disease state"] != "Healthy"].reset_index(drop=True)
            assert np.array_equal(t.sledai.values, u.sledai.astype(float).values)
            t["neutro percent"] = pd.to_numeric(u["imputed neutrophil percentage"], errors="coerce")
        t = t[t.groupby("person").person.transform("size") > 1].copy()
        w = proxy(t, t.index)
        w["sledai"] /= 4
        for var in [
            "sledai",
            "cs daily dose",
            "lympho percent",
            "neutro percent",
            "leukocytes",
            "crp",
            "24h proteinuria",
            "albumin",
            "a-dsdna antibodies",
            "renal",
            "low c3",
            "low c4",
            "hemato",
            "skin",
            "joints",
        ]:
            if var not in t:
                continue
            for adjusted in [False, True] if var == "sledai" else [False]:
                cov = [var] + (
                    (["neutro percent", "cs daily dose"] if num == 72326 else ["neutro percent"])
                    if adjusted
                    else []
                )
                y = w.dropna(subset=cov).copy()
                y = y[y.groupby("person").person.transform("size") > 1]
                z = y[lab + cov] - y.groupby("person")[lab + cov].transform("mean")
                if len(z) < 10 or z[var].std() < 0.00001:
                    continue
                if var not in ["sledai", "renal", "low c3", "low c4", "hemato", "skin", "joints"]:
                    z[var] /= y[var].std()
                for m in lab if var == "sledai" else ["Joint"]:
                    (rows if var == "sledai" else ar).append(
                        dict(
                            study=num,
                            measure=var,
                            model=m,
                            adjusted=adjusted,
                            persons=y.person.nunique(),
                            **coeff(z[m], z[cov], var, y.person),
                        )
                    )
                if var == "sledai" and not adjusted:
                    detail.append(z[["Joint", "sledai"]].assign(study=num))
    print(save(rows, "visits", True).round(5).to_string(index=False))
    print(save(ar, "phenotype", True).round(5).to_string(index=False))
    pd.concat(detail).to_pickle("visits.pkl")


def drug():
    r = []
    for num in [88885, 88886]:
        t = pd.read_pickle(f"array{num}.pkl")
        v = proxy(t, t[t.visit == "baseline"].index)
        for m in lab:
            w = v.pivot(index="person", columns="visit", values=m).join(
                v.groupby("person").treatment.first()
            )
            for vis in ["week16", "week52"]:
                z = w.dropna(subset=["baseline", vis]).copy()
                z["treated"] = (z.treatment != "Placebo").astype(float)
                for mod in ["Treatment", "Interaction"]:
                    x = z[["baseline", "treated"]].copy()
                    if mod == "Interaction":
                        x["int"] = x.baseline * x.treated
                    r.append(
                        dict(
                            study=num,
                            week=int(vis[4:]),
                            model=m,
                            contrast=mod,
                            **coeff(
                                z[vis] - z.baseline,
                                sm.add_constant(x),
                                "treated" if mod == "Treatment" else "int",
                            ),
                        )
                    )
    print(save(r, "treatment", True).round(4).to_string(index=False))


if __name__ == "__main__":
    baseline()
    longitudinal()
    drug()
