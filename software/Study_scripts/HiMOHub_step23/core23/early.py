from data import *
import statsmodels.api as sm

scores, clin = pd.read_pickle(Q / "serial.pkl")
stages = {
    "117239": [1, 12],
    "201827": [12, 52],
    "130588": [4, 16],
    "140684": [4, 16],
    "268958": [4, 12],
    "69967": [4, 12],
    "193128": [4, 12],
}


def pooled(t):
    h = []
    for label, g in [("All", t), ("Psoriasis", t[t.dx == "PsO"])]:
        for term, r in g.groupby("marker"):
            if len(r) < 3:
                continue
            a = st.ttest_1samp(r.beta, 0)
            h.append(
                [
                    label,
                    term,
                    r.people.sum(),
                    len(r),
                    r.beta.gt(0).sum(),
                    r.beta.mean(),
                    *a.confidence_interval(),
                    a.pvalue,
                ]
            )
    return pd.DataFrame(h, columns="scope marker people studies positive beta lo hi p".split())


def run():
    sets = {}
    regs = []
    paired = []
    maps = []
    for code, (w, end) in stages.items():
        g, t = scores[code], clin[code].copy()
        dx = "AD" if code in ["130588", "140684"] else "PsO"
        t = t[~t.ref & t.arm.ne("Placebo") & t.week.isin([0, w, end])]
        t = t[t.groupby("who").week.transform("nunique") == 3].copy()
        assert not t.duplicated(["who", "week"]).any()
        x = g.loc[t.index]
        u = g.loc[clin[code].week == 0]
        zz = (x - u.mean()) / u.std(ddof=0)
        for k, gl in genes.items():
            a = [j for j in gl if j in x and u[j].std() > 0.05 and zz[j].notna().all()]
            if len(a) < max(2, 0.5 * len(gl)):
                continue
            f = zz[a].mean(axis=1)
            b = ((u[a] - u[a].mean()) / u[a].std(ddof=0)).mean(1)
            t[k] = (f - b.mean()) / b.std(ddof=0)
            maps.append(["GSE" + code, k, "|".join(a)])
        print(code, len(t) / 3, t.columns.tolist())
        t = t.set_index(["who", "week"]).sort_index()
        if "T17" in t and "Residency" in t:
            t["T17 minus residency"] = t.T17 - t.Residency
        b = t.xs(0, level="week")
        m1 = t.xs(w, level="week")
        s = t.xs(end, level="week")
        assert m1.index.equals(b.index) and b.index.equals(s.index)
        sets[code] = t
        for k in b.columns.drop(["arm", "ref"]):
            for early, later, a, c in [(0, w, b, m1), (w, end, m1, s), (0, end, b, s)]:
                paired.append(["GSE" + code, dx, k, early, later, *test(c[k] - a[k])])
            if k == "Skin stress":
                continue
            x = pd.concat(
                [
                    b["Skin stress"].rename("base"),
                    m1["Skin stress"].rename("early"),
                    m1[k].rename("marker"),
                    pd.get_dummies(b.arm, drop_first=True, dtype=float),
                ],
                axis=1,
            )
            if (
                len(x) - x.shape[1] < 6
                or np.linalg.matrix_rank(sm.add_constant(x)) < x.shape[1] + 1
            ):
                continue
            y = s["Skin stress"]
            mod = sm.OLS(y, sm.add_constant(x)).fit(cov_type="HC3", use_t=True)
            regs.append(
                [
                    "GSE" + code,
                    dx,
                    k,
                    w,
                    end,
                    len(x),
                    mod.params.marker,
                    *mod.conf_int().loc["marker"],
                    mod.pvalues.marker,
                ]
            )
    pd.to_pickle(sets, Q / "phases.pkl")
    export(pd.DataFrame(maps, columns=["study", "program", "genes"]), "serial_genes")
    t = export(
        pd.DataFrame(regs, columns="study dx marker early later people beta lo hi p".split()),
        "serial_slopes",
        ["dx"],
    )
    z0 = export(pooled(t), "serial_summary", ["scope"])
    a = export(
        pd.DataFrame(
            paired, columns="study dx marker start end people higher beta lo hi p".split()
        ),
        "serial_changes",
        ["dx"],
    )
    r = []
    for code, (w, end) in stages.items():
        t = sets[code]
        b = t.xs(0, level="week")
        h = t.xs(w, level="week")
        s = t.xs(end, level="week")
        for j, k in enumerate([h, b, s]):
            for f in b.columns.drop(["arm", "ref"]):
                r.append([code, f, ["Early", "Baseline", "Late"][j], len(b), k[f].mean()])
    c = pd.DataFrame(r, columns="study marker phase people mean".split())
    x = c.pivot(index=["study", "marker", "people"], columns="phase", values="mean").reset_index()
    u = []
    for term, v in x.groupby("marker"):
        if len(v) < 3:
            continue
        for lhs, rhs in [("Early", "Baseline"), ("Late", "Early"), ("Late", "Baseline")]:
            u.append([term, lhs, rhs, v.people.sum(), *test(v[lhs] - v[rhs])])
    p = export(
        pd.DataFrame(u, columns="marker lhs rhs people studies higher beta lo hi p".split()),
        "serial_phases",
        ["lhs", "rhs"],
    )
    print(z0.round(3).to_string(index=False))
    print(
        p[(p.q < 0.1) | p.marker.isin(["T17", "Residency", "T17 minus residency"])]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
