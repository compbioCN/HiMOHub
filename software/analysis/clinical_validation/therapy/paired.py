from collect import *

keys = ["Four", "Early", "S100", "Complement", "Effector", "M", "Axis", "Ratio"]


def resid(v, c):
    X = np.column_stack([np.ones(len(v)), *c])
    assert np.linalg.matrix_rank(X) == X.shape[1]
    return v - X @ np.linalg.pinv(X) @ v


def rfit(v, t, c):
    x = resid(v, c)
    y = resid(t, c)
    n = len(v)
    df = n - len(c) - 2
    r = np.corrcoef(x, y)[0, 1]
    lo, hi = np.tanh(np.arctanh(r) + np.array([-1, 1]) * st.norm.ppf(0.975) / np.sqrt(df - 1))
    return dict(n=n, r=r, lo=lo, hi=hi, p=2 * st.t.sf(abs(r) * np.sqrt(df / (1 - r * r)), df))


def fit(v, t, c):
    X = np.column_stack([st.zscore(v), np.ones(len(t)), *c])
    assert np.linalg.matrix_rank(X) == X.shape[1]
    f = sm.OLS(st.zscore(t), X).fit(cov_type="HC3", use_t=True)
    lo, hi = f.conf_int()[0]
    return dict(n=len(v), beta=f.params[0], lo=lo, hi=hi, p=f.pvalues[0])


def one(x):
    t = st.ttest_1samp(x, 0)
    lo, hi = t.confidence_interval()
    return dict(n=len(x), mean=np.mean(x), lo=lo, hi=hi, p=t.pvalue)


def longitudinal():
    frames = pd.read_pickle(H / "private.pkl")
    means = []
    gaps = []
    corr = []
    predict = []
    dynamic = []
    clin = []
    test = []
    components = []
    others = []
    res = []
    for (cohort, w), (b0, l0, b, l) in frames.items():
        d = b - b0
        y = l - l0
        n = len(l0)
        cov = [l0.Drug] if cohort == "PsO" else []
        cfg = dict(cohort=cohort, time=w)
        for k in [x for x in keys + ["S100clean", "CXCL", "Innate"] + markers if x in y]:
            for tag, score in [("Blood", d[k]), ("Local", y[k])]:
                means.append(dict(**cfg, key=k, side=tag, **one(score)))
            gaps.append(dict(**cfg, key=k, **one(y[k] - d[k])))
            corr.append(dict(**cfg, key=k, **rfit(d[k], y[k], cov)))
            if cohort == "PsO":
                for phase, resp, xx, zz in [
                    ("Current", l.PASI, l[k], b[k]),
                    ("Change", y.PASI, y[k], d[k]),
                    ("Effect", y.PASI, l0[k], b0[k]),
                ]:
                    if phase == "Effect" and w != 12:
                        continue
                    adjust = cov + ([l0.PASI] if phase == "Effect" else [b0[k], l0[k], l0.PASI])
                    clin.append(dict(**cfg, key=k, model=phase, **fit(xx, resp, [zz, *adjust])))
                # Molecular residual at week 12 after accounting for blood trajectory and initial RNA.
                if w == 12:
                    y0 = y[k]
                    base = [l0[k], b0[k], *cov]
                    for label, series in [
                        ("Matched", [d[k]]),
                        ("Blood panel", [d[m] for m in ["Four", "Early", "S100", "Axis", "Ratio"]]),
                    ]:
                        z = np.column_stack([np.ones(n), *base])
                        x = np.column_stack([z, *series])

                        def loo(x):
                            inv = np.linalg.pinv(x)
                            r = y0 - x @ inv @ y0
                            return r / (1 - np.diag(x @ inv))

                        err1 = loo(z)
                        err2 = loo(x)
                        predict.append(
                            dict(
                                **cfg,
                                key=k,
                                model=label,
                                n=n,
                                mae_base=abs(err1).mean(),
                                mae_blood=abs(err2).mean(),
                                delta=abs(err1).mean() - abs(err2).mean(),
                                q2=1 - (err2**2).sum() / (err1**2).sum(),
                            )
                        )
        for a, z in [
            ("Early", "S100"),
            ("Early", "S100clean"),
            ("S100", "Complement"),
            ("Four", "Early"),
            ("Four", "S100clean"),
            ("Four", "Effector"),
            ("Early", "Effector"),
            ("S100clean", "Effector"),
        ]:
            ctrl = [d[a], d[z], l0[a], l0[z], b0[a], b0[z], *cov]
            for tag, C in [
                ("Blood", ctrl),
                ("Markers", ctrl + [y[g] for g in ["M", "T", "F", "E"] if g in y]),
            ]:
                dynamic.append(dict(**cfg, panel=a, partner=z, model=tag, **rfit(y[a], y[z], C)))
                if (a, z) in [
                    ("Early", "S100"),
                    ("Four", "Early"),
                    ("Four", "Effector"),
                    ("Four", "S100clean"),
                ] and tag == "Markers":
                    res.append(
                        pd.DataFrame(
                            dict(**cfg, panel=a, partner=z, x=resid(y[a], C), y=resid(y[z], C))
                        )
                    )
        for a, z in [
            ("Four", "Effector"),
            ("Four", "Early"),
            ("Four", "S100clean"),
            ("Early", "S100"),
        ]:
            c = [d[a], l0[a], b0[a], l0[z], *cov]
            for tag, C in [
                ("Baseline", c),
                ("Lineage", c + [y[g] for g in ["M", "T", "F", "E"] if g in y]),
            ]:
                test.append(dict(**cfg, key=a, target=z, model=tag, **fit(y[a], y[z], C)))
        for s, t in [("CXCL", "Innate"), ("Innate", "CXCL")]:
            for z in ["Effector", "Early", "S100clean"]:
                cc = [d[s], d[t], y[t], l0[s], l0[t], l0[z], *cov]
                components.append(dict(**cfg, key=s, target=z, **fit(y[s], y[z], cc)))
        for m in ["Four", "Early", "S100", "Effector"]:
            for side, a, r in [("local", y[m], d[m]), ("blood", d[m], y[m])]:
                q = fit(a, y["M"], [r, l0[m], b0[m], l0["M"], *cov])
                others.append(dict(**cfg, key=m, side=side, **q))
    for name, f, cols in [
        ("shifts", means, ["cohort"]),
        ("gap", gaps, ["cohort"]),
        ("correlation", corr, ["cohort"]),
        ("conditional", dynamic, ["model"]),
        ("targets", test, ["model"]),
        ("clinical", clin, []),
        ("components", components, []),
        ("myeloid", others, []),
    ]:
        t = pd.DataFrame(f)
        t["q"] = (
            t.groupby(cols).p.transform(st.false_discovery_control)
            if cols
            else st.false_discovery_control(t.p)
        )
        save(t, name)
        q = t[(t.cohort == "PsO") & (t.time == 12)]
        if name == "conditional":
            q = q[q.model == "Markers"]
        if name in ["clinical", "components"]:
            q = q[q.q < 0.1]
        if name in ["targets", "shifts", "myeloid"]:
            continue
        print(name, q.round(4).to_string(index=False))
        if name == "conditional":
            print(t[(t.model == "Markers") & (t.q < 0.05)].round(4).to_string(index=False))
    print(save(predict, "prediction").query('model=="Matched"').round(3).to_string(index=False))
    pd.concat(res).to_pickle("resid.pkl")


if __name__ == "__main__":
    longitudinal()
