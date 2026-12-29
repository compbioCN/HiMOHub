from branch import *


def main():
    u = read("trial_scores.tsv").query('visit=="change"').copy()
    u["contrast"] = u["Vascular"] - u["Immediate early"]
    shifts = []
    for (cohort, arm), t in u.groupby(["cohort", "arm"]):
        x = t.contrast
        test = st.ttest_1samp(x, 0)
        lo, hi = test.confidence_interval()
        shifts.append(
            dict(cohort=cohort, arm=arm, n=len(t), shift=x.mean(), lo=lo, hi=hi, p=test.pvalue)
        )
    fits = []
    for cohort, t in u.groupby("cohort"):
        if t.arm.nunique() < 2:
            continue
        for k in ["Vascular", "Immediate early", "contrast"]:
            x = t.loc[t.arm == "active", k]
            y = t.loc[t.arm == "placebo", k]
            test = st.ttest_ind(x, y, equal_var=False)
            lo, hi = test.confidence_interval()
            fits.append(
                dict(
                    cohort=cohort,
                    program=k,
                    n=len(x),
                    ref_n=len(y),
                    diff=x.mean() - y.mean(),
                    lo=lo,
                    hi=hi,
                    p=test.pvalue,
                )
            )
    a = bh(pd.DataFrame(shifts))
    b = bh(pd.DataFrame(fits))
    save(a, "tx_shifts")
    save(b, "tx_drug")
    print(a)
    print(b)
    print(u.groupby("arm")[["Vascular", "Immediate early"]].agg(["min", "max"]))


if __name__ == "__main__":
    main()
