from results import *


def component():
    tests = []
    extreme = []
    for name, z in baseline().groupby("batch"):
        z["race"] = z.race.where(
            z.race.isin(["white", "afr_amer", "amer_ind_ak_native"]), "remaining"
        )
        for k in ["SLEDAI", "DNA", "C3", "C4"]:
            d = z.dropna(subset=["age", k])
            y = st.zscore(d[k].rank())
            X = np.column_stack(
                [st.zscore(d[key].rank()) for key in ["Treg", "MAIT", "STAT1"]]
                + [
                    np.ones(len(d)),
                    d.age,
                    *pd.get_dummies(d[["sex", "race"]], drop_first=True, dtype=float).values.T,
                ]
            )
            fit = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
            for j, feature in enumerate(["Treg", "MAIT", "STAT1"]):
                tests.append(
                    dict(
                        trial=name,
                        feature=feature,
                        clinical=k,
                        n=len(d),
                        beta=fit.params[j],
                        lo=fit.conf_int()[j, 0],
                        hi=fit.conf_int()[j, 1],
                        p=fit.pvalues[j],
                    )
                )
        v = z[
            z.c3base.isin(["N", "L", "H"])
            & z.c4base.isin(["N", "L", "H"])
            & z.adna_at_baseline.str.endswith(("Positive", "Negative"))
        ].copy()
        v["positive"] = v.adna_at_baseline.str.endswith("Positive").astype(int)
        v["low"] = ((v.c3base == "L") | (v.c4base == "L")).astype(int)
        w = v[v.positive.eq(v.low)]
        score = (w.Balance - z.Balance.mean()) / z.Balance.std(ddof=0)
        test = st.ttest_ind(score[w.positive.eq(1)], score[w.positive.eq(0)], equal_var=False)
        lo, hi = test.confidence_interval()
        extreme.append(dict(trial=name, n=len(w), beta=(lo + hi) / 2, lo=lo, hi=hi, p=test.pvalue))
    save(tests, "components")
    save(extreme, "serology")


if __name__ == "__main__":
    component()
