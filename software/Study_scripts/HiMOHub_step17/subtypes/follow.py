from trial import *


def stability():
    rows = []
    trajectory = []
    for num in [88885, 88886]:
        t = pd.read_pickle(f"array{num}.pkl")
        v = proxy(t, t[t.visit == "baseline"].index)
        for m in ["Joint", "IFN"]:
            w = v.pivot(index="person", columns="visit", values=m).join(
                v.groupby("person").treatment.first()
            )
            for vis in ["week16", "week52"]:
                z = w.dropna(subset=["baseline", vis]).copy()
                for arm, u in [
                    ("All", z),
                    ("Placebo", z[z.treatment == "Placebo"]),
                    ("Treated", z[z.treatment != "Placebo"]),
                ]:
                    rows.append(
                        dict(
                            study=num,
                            week=int(vis[4:]),
                            measure=m,
                            arm=arm,
                            **pair(u.baseline, u[vis]),
                        )
                    )
                if m == "Joint":
                    trajectory.append(
                        pd.DataFrame(
                            dict(
                                week=int(vis[4:]),
                                study=num,
                                baseline=z.baseline,
                                follow=z[vis],
                                placebo=z.treatment == "Placebo",
                            )
                        ).reset_index(drop=True)
                    )
    p = save(rows, "stability", True)
    print(p[p.measure == "Joint"].round(4).to_string(index=False))
    pd.concat(trajectory).to_pickle("stability.pkl")


def adjustment():
    a = pd.read_pickle("array88884.pkl")
    prev = pd.read_pickle(L / "tmp_scores88884.pkl")
    sys.path.insert(0, str(L))
    from bulk import meta

    o = meta(88884).reset_index(drop=True)
    q = prev.loc[o.group == "SLE"].reset_index(drop=True)
    assert np.array_equal(a.batch, o[o.group == "SLE"].batch)
    a["Balance"] = q.Balance
    rows = []
    quart = []
    for i, (batch, t) in enumerate(a.groupby("batch")):
        v = proxy(t, t.index)
        v["race"] = v.race.where(v.race.isin(["white", "afr_amer", "amer_ind_ak_native"]), "other")
        for y, tag in zip(["sledai", "antidsdna", "c3", "c4"], ["SLEDAI", "DNA", "C3", "C4"]):
            w = v.copy()
            w["age"] = pd.to_numeric(w.age_at_baseline, errors="coerce")
            w["Y"] = pd.to_numeric(w[y + "_at_baseline"], errors="coerce")
            w = w.dropna(subset=["Y", "age"])
            z = scale(w[["Joint", "Balance", "Y"]].rank())
            c = pd.get_dummies(w[["age", "race", "sex"]], drop_first=True, dtype=float)
            X = sm.add_constant(c.join(z[["Joint", "Balance"]]))
            for model in ["Joint", "Balance", "Difference"]:
                if model == "Difference":
                    X = X.drop(columns=["Joint", "Balance"])
                    X["Difference"] = (z.Joint - z.Balance) / 2
                    X["Average"] = (z.Joint + z.Balance) / 2
                rows.append(
                    dict(
                        trial=i + 1,
                        measure=tag,
                        model=model,
                        r=z.Joint.corr(z.Balance),
                        **coeff(z.Y, X, model),
                    )
                )
        case = v[
            v.adna_at_baseline.str.endswith(("Positive", "Negative"))
            & v.c3base.isin(["N", "L", "H"])
            & v.c4base.isin(["N", "L", "H"])
        ].copy()
        case["both"] = case.adna_at_baseline.str.endswith("Positive") & (
            (case.c3base == "L") | (case.c4base == "L")
        )
        for (j, k), u in case.groupby(
            [pd.qcut(case.Joint, 3, labels=False), pd.qcut(case.Balance, 3, labels=False)]
        ):
            ci = st.binomtest(int(u.both.sum()), len(u)).proportion_ci()
            quart.append(
                dict(
                    trial=i + 1,
                    coupling=j + 1,
                    balance=k + 1,
                    n=len(u),
                    both=int(u.both.sum()),
                    fraction=u.both.mean(),
                    lo=ci.low,
                    hi=ci.high,
                )
            )
    print(save(rows, "conditional", True).round(4).to_string(index=False))
    print(save(quart, "serology").round(3).to_string(index=False))


if __name__ == "__main__":
    stability()
    adjustment()
