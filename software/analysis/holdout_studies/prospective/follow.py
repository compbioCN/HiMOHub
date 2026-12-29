from prep import *

last = {"PsO": 12, "Stable": 15, "Acute": 84}
strata = ["HL", "HU", "LL", "LU"]


def calc(dd, out, pred, cov, contr=None):
    d = dd.dropna(subset=[out] + pred + cov)
    X = sm.add_constant(d[pred + cov].astype(float))
    assert X.columns[0] == "const" and np.linalg.matrix_rank(X) == X.shape[1]
    m = sm.OLS(d[out], X).fit(cov_type="HC3", use_t=True)
    v = m.t_test(np.r_[0, contr if contr is not None else [1], np.zeros(len(cov))])
    lo, hi = v.conf_int()[0]
    return dict(n=len(d), beta=v.effect.item(), se=v.sd.item(), lo=lo, hi=hi, p=v.pvalue.item())


def adjust(tab, g):
    tab = pd.DataFrame(tab)
    assert not tab.p.isna().any()
    tab["q"] = tab.groupby(g).p.transform(st.false_discovery_control)
    return tab


def loo(d, out, cols):
    y = d[out].to_numpy()
    X = np.column_stack([np.ones(len(d)), d[cols].to_numpy()])
    assert np.linalg.matrix_rank(X) == X.shape[1]
    h = X @ np.linalg.pinv(X)
    assert max(h.diagonal()) < 0.999
    err = (y - h @ y) / (1 - h.diagonal())
    return err


def run():
    base, v = pd.read_pickle(Q / "paired.pkl")
    pres = []
    tr = []
    ols = []
    test = []
    boot = []
    resp = []
    arms = {
        "PsO": ["Ustekinumab", "Adalimumab"],
        "Stable": ["Placebo", "GSK2269557"],
        "Acute": ["Placebo", "All NEMI"],
    }
    for (cohort, day), tab in v.items():
        f = base[cohort]
        isfin = day == last[cohort]
        t = dict(cohort=cohort, time=day, final=int(isfin))
        d = tab.copy()
        for k in strata[0:3]:
            d[k] = d.stratum.eq(k).astype(int)
        for code in strata:
            a = d[d.stratum == code]
            b = f[f.stratum == code]
            rec = dict(
                **t,
                group=code,
                n0=len(b),
                n=len(a),
                untreated0=b.arm.eq(-1).sum(),
                above_baseline_cut=a.retained_high.sum(),
                high_at_visit=a.high_visit.sum(),
                flag_at_visit=a.repeat_flag.sum(),
                local0=a.local.mean(),
                local_at_visit=a.follow_local.mean(),
                blood0=a.blood.mean(),
                blood_at_visit=a.follow_blood.mean(),
            )
            for j, arm in enumerate(arms[cohort]):
                rec["arm" + str(j)] = arm
                rec["count" + str(j)] = a.arm.eq(j).sum()
            if cohort == "PsO":
                rec.update(pasi0=a.PASI0.mean(), pasi=a.PASI.mean(), pasi75=a.PASI75.sum())
            pres.append(rec)
            for key in disjoint + (["PASI"] if cohort == "PsO" else []):
                tr.append(
                    dict(
                        **t,
                        group=code,
                        n=len(a),
                        outcome=key,
                        mean0=a[key + "0"].mean(),
                        mean=a[key].mean(),
                        sd=a[key].std(),
                    )
                )
        if cohort == "PsO":
            for code, s in [("others", d), ("LL", d[d.low]), ("HU", d[d.high])]:
                u = s[s.flag == 1]
                r = s[s.flag == 0]
                ft = st.fisher_exact(
                    [
                        [u.PASI75.sum(), len(u) - u.PASI75.sum()],
                        [r.PASI75.sum(), len(r) - r.PASI75.sum()],
                    ]
                )
                resp.append(
                    dict(
                        **t,
                        comparison=code,
                        HL_n=len(u),
                        HL_responded=u.PASI75.sum(),
                        other_n=len(r),
                        other_responded=r.PASI75.sum(),
                        p=ft.pvalue,
                    )
                )
        for key in disjoint + (["PASI"] if cohort == "PsO" else []) + ["follow_local"]:
            start = "local" if key == "follow_local" else key + "0"
            cov = [start, "arm"]
            for lab, pred, adj, contr in [
                ("HL vs others", ["flag"], cov, None),
                ("gap", ["gapSD"], cov, None),
                ("residual", ["excessSD"], cov, None),
                ("HL vs LL", ["HL", "HU", "LL"], cov, [1, 0, -1]),
                ("HL vs HU", ["HL", "HU", "LL"], cov, [1, -1, 0]),
                ("interaction", ["HL", "HU", "LL"], cov, [1, -1, -1]),
                ("gap given mean", ["gapSD"], cov + ["average"], None),
            ] + (
                [
                    ("local given blood", ["local"], cov + ["blood"], None),
                    ("blood given local", ["blood"], cov + ["local"], None),
                ]
                if key != "follow_local"
                else []
            ):
                d["average"] = (d.rp + d.bp) / 2
                effect = calc(d, key, pred, adj, contr)
                ols.append(dict(**t, comparison=lab, outcome=key, **effect))
            if isfin and key != "follow_local":
                err0 = loo(d, key, cov)
                for k in ["flag", "gapSD", "excessSD", "local", "blood"]:
                    err1 = loo(d, key, cov + [k])
                    test.append(
                        dict(
                            **t,
                            outcome=key,
                            predictor=k,
                            n=len(d),
                            base_mae=np.mean(abs(err0)),
                            augmented_mae=np.mean(abs(err1)),
                            mae_gain=np.mean(abs(err0) - abs(err1)),
                            mse_gain=1 - (err1 @ err1) / (err0 @ err0),
                        )
                    )
    pres = export(pres, "retention")
    export(tr, "levels")
    export(adjust(resp, ["final"]), "responses")
    print(pres[pres.final.eq(1)].round(3).to_string(index=False))
    print("LOO")
    print(export(test, "heldout").query('predictor=="gapSD"').round(3).to_string(index=False))
    ols = pd.DataFrame(ols)
    ols["family"] = np.select(
        [ols.outcome.eq("follow_local"), ols.comparison.isin(["HL vs others", "gap"])],
        ["Repeat", "Primary"],
        "Secondary",
    )
    alltests = adjust(ols, ["family", "final"])
    z = export(alltests, "outcomes")
    print(
        z[(z.final == 1) & ((z.family == "Primary") | (z.p < 0.025))]
        .round(4)
        .to_string(index=False)
    )
    print("Early")
    print(z[(z.final == 0) & (z.p < 0.01)].round(4).to_string(index=False))
    # Descriptive synthesis for the two COPD follow-up cohorts only
    m = []
    for (typ, key), g in z[(z.final == 1) & (z.cohort != "PsO") & (z.family == "Primary")].groupby(
        ["comparison", "outcome"]
    ):
        w = 1 / g.se**2
        sd = 1 / np.sqrt(w.sum())
        b = np.average(g.beta, weights=w)
        m.append(
            dict(
                comparison=typ,
                outcome=key,
                n=g.n.sum(),
                beta=b,
                se=sd,
                lo=b - 1.96 * sd,
                hi=b + 1.96 * sd,
                p=2 * st.norm.sf(abs(b / sd)),
                p_heterogeneity=st.chi2.sf(np.sum(w * (g.beta - b) ** 2), 1),
            )
        )
    u = pd.DataFrame(m)
    u["q"] = st.false_discovery_control(u.p)
    print(export(u, "copd").round(3).to_string(index=False))


if __name__ == "__main__":
    run()
