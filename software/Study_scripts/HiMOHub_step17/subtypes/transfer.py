from trial import *
from sklearn.metrics import roc_auc_score, roc_curve
from scipy.special import expit


def frozen():
    a = pd.read_pickle("array88884.pkl")
    t1 = a.batch == "ILLUMINATE-1"
    assert t1.sum() == 879
    z = proxy(a, a[t1].index)

    def Z(q):
        return (q - q[t1].mean()) / q[t1].std()

    expr = Z(a[[g for g in genes if g in a]])
    y = score(expr, {"Treg": mk["Treg"], "MAIT": mk["MAIT-like"]})
    z["Balance"] = Z(y.Treg - y.MAIT)
    z["IFNandBal"] = z.IFN * z.Balance
    z["cross"] = z.Joint * z.Balance
    z = z[
        z.adna_at_baseline.str.endswith(("Positive", "Negative"))
        & z.c3base.isin(["N", "L", "H"])
        & z.c4base.isin(["N", "L", "H"])
    ].copy()
    z["case"] = (
        z.adna_at_baseline.str.endswith("Positive") & ((z.c3base == "L") | (z.c4base == "L"))
    ).astype(int)
    i = z.batch == "ILLUMINATE-1"
    cut = z.loc[i, ["Joint", "Balance"]].quantile([1 / 3, 2 / 3])
    save(cut.rename_axis("fraction").reset_index(), "threshold")
    z["tJ"] = np.digitize(z.Joint, cut.Joint) + 1
    z["tB"] = np.digitize(z.Balance, cut.Balance) + 1
    counts = []
    trend = []
    ext = []
    for j, (k, b) in enumerate(z.groupby("batch")):
        for (m, n), u in b.groupby(["tJ", "tB"]):
            ci = st.binomtest(int(u.case.sum()), len(u)).proportion_ci()
            counts.append(
                dict(
                    trial=j + 1,
                    coupling=m,
                    balance=n,
                    n=len(u),
                    active=int(u.case.sum()),
                    fraction=u.case.mean(),
                    lo=ci.low,
                    hi=ci.high,
                )
            )
        lo = b[(b.tJ == 1) & (b.tB == 1)]
        hi = b[(b.tJ == 3) & (b.tB == 3)]
        risk = hi.case.mean() / lo.case.mean()
        se = np.sqrt(1 / hi.case.sum() - 1 / len(hi) + 1 / lo.case.sum() - 1 / len(lo))
        ext.append(
            dict(
                trial=j + 1,
                high=len(hi),
                high_active=hi.case.sum(),
                low=len(lo),
                low_active=lo.case.sum(),
                ratio=risk,
                lo=risk * np.exp(-1.96 * se),
                hi=risk * np.exp(1.96 * se),
                p=st.fisher_exact(
                    [
                        [hi.case.sum(), len(hi) - hi.case.sum()],
                        [lo.case.sum(), len(lo) - lo.case.sum()],
                    ]
                ).pvalue,
            )
        )
        b = b.copy()
        b["age"] = pd.to_numeric(b.age_at_baseline)
        b["race"] = b.race.where(b.race.isin(["white", "afr_amer", "amer_ind_ak_native"]), "other")
        cov = pd.get_dummies(b[["age", "sex", "race"]], drop_first=True, dtype=float)
        for cols in [["Joint", "Balance"], ["Joint", "Balance", "cross"]]:
            fit = sm.GLM(
                b.case, sm.add_constant(cov.join(b[cols])), family=sm.families.Binomial()
            ).fit(cov_type="HC3")
            for m in cols if len(cols) == 2 else ["cross"]:
                trend.append(
                    dict(
                        trial=j + 1,
                        model=m,
                        n=len(b),
                        odds_ratio=np.exp(fit.params[m]),
                        lo=np.exp(fit.conf_int().loc[m, 0]),
                        hi=np.exp(fit.conf_int().loc[m, 1]),
                        p=fit.pvalues[m],
                    )
                )
    print(save(counts, "frozen", False).round(3).to_string(index=False))
    print(save(ext, "extreme", True).to_string(index=False))
    print(save(trend, "odds", True).round(4).to_string(index=False))
    models = {
        "Cell balance": ["Balance"],
        "IFN": ["IFN"],
        "Coupling": ["Joint"],
        "Both": ["Joint", "Balance"],
        "IFN and balance": ["IFN", "Balance"],
    }
    coef = []
    pred = []
    curves = []
    test = z[~i].case.values
    for name, cols in models.items():
        X = sm.add_constant(z[cols])
        f = sm.GLM(z.loc[i, "case"], X[i], family=sm.families.Binomial()).fit()
        coef.extend([dict(model=name, term=k, beta=w) for k, w in f.params.items()])
        y = f.predict(X[~i]).values
        pred.append(y)
        fp, tp, th = roc_curve(test, y)
        curves.extend([dict(model=name, fpr=x, tpr=y) for x, y in zip(fp, tp)])
    pred = np.array(pred)
    rng = np.random.default_rng(36103)

    def auc(i):
        a = pred[:, i]
        b = test[i]
        n = b.sum()
        m = len(b) - n
        return (st.rankdata(a, axis=1)[:, b == 1].sum(1) - n * (n + 1) / 2) / (n * m)

    full = auc(np.arange(len(test)))
    rep = np.array([auc(rng.integers(0, len(test), len(test))) for _ in range(4999)])
    rows = []
    diff = []
    for j, name in enumerate(models):
        l, h = np.quantile(rep[:, j], [0.025, 0.975])
        rows.append(dict(model=name, n=len(test), AUC=full[j], lo=l, hi=h))
        if j == 3:
            continue
        d = rep[:, 3] - rep[:, j]
        l, h = np.quantile(d, [0.025, 0.975])
        diff.append(
            dict(
                model=name,
                delta=full[3] - full[j],
                lo=l,
                hi=h,
                p=min(1, 2 * (1 + min((d <= 0).sum(), (d >= 0).sum())) / 5000),
            )
        )
    print(save(rows, "auc").round(5))
    print(save(diff, "increment", True).round(6))
    save(coef, "coefficients")
    pd.DataFrame(curves).to_pickle("roc.pkl")


if __name__ == "__main__":
    frozen()
