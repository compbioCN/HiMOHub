"""Target-blind transfer of transcript signatures between three epithelial settings."""

from segments import *


def skinfit(p):
    n = np.array([len(x) for x in p])
    mu = np.array([x.mean() for x in p])
    v = np.array([x.var() for x in p]) * n / n.sum() ** 2
    m = mu @ n / n.sum()
    ds = v.sum() ** 2 / (v**2 / (n - 1)).sum()
    rad = np.sqrt(v.sum()) * st.t.ppf(0.975, ds)
    return dict(
        people=n.sum(),
        sites=n.sum(),
        beta=m,
        lo=m - rad,
        hi=m + rad,
        p=2 * st.t.sf(abs(m) / np.sqrt(v.sum()), ds),
    )


def welch(x, y):
    r = st.ttest_ind(x, y, equal_var=False)
    l, h = r.confidence_interval()
    return dict(
        people=len(x) + len(y),
        sites=len(x) + len(y),
        beta=x.mean() - y.mean(),
        lo=l,
        hi=h,
        p=r.pvalue,
    )


def run():
    d, _, g, sig = pd.read_pickle(W / "history25/private/joint.pkl")
    s = pd.read_pickle(W / "epith26/private/pairs.pkl")[-1]
    m = pd.read_pickle(W / "air26/private/scores.pkl")[0].query("study=='GSE4302'")
    y = pd.read_pickle(W / "air26/private/GSE4302.pkl")[1].loc[m.index]
    r = y[m.state.isin(["Healthy", "Baseline"])]
    genes = sorted(
        set(g)
        & set(y.columns[(r.std() > 0.05) & y.notna().all()])
        & set(pd.read_pickle(W / "epith26/private/pairs.pkl")[2])
    )
    u = (y[genes] - r[genes].mean()) / r[genes].std()
    case = u[m.state == "Fluticasone"]
    ctrl = u[m.state == "Healthy"]
    assert len(case) == 19 and len(ctrl) == 28
    h = (
        pd.read_pickle(W / "history25/private/complete.pkl")
        .query("contrast=='All'")
        .set_index("gene")
    )
    t = (
        pd.read_pickle(W / "epith26/private/complete.pkl")
        .query("scope=='All' and family=='Gene' and arm=='Active' and endpoint=='Follow-up'")
        .set_index("feature")
    )
    a = pd.DataFrame(
        {"beta": case.mean() - ctrl.mean(), "p": st.ttest_ind(case, ctrl, equal_var=False).pvalue}
    )
    tests = {"Gut": h.loc[genes], "Skin": t.loc[genes], "Airway": a.loc[genes]}
    print(len(genes))
    # Transfer top 50 up and top 50 down genes selected only in the source tissue.
    weights = []
    trans = []
    qc = []
    tracks = []
    for name, data in tests.items():
        assert np.isfinite(data[["p", "beta"]]).all().all()
        up = data[data.beta > 0].nsmallest(50, "p")
        dn = data[data.beta < 0].nsmallest(50, "p")
        for label, v in [("Higher", up), ("Lower", dn)]:
            for j, (k, line) in enumerate(v.iterrows()):
                weights.append(
                    dict(
                        origin=name,
                        direction=label,
                        rank=j + 1,
                        gene=k,
                        beta=line.beta,
                        nominal_p=line.p,
                    )
                )

        def read(x):
            return x[up.index].mean(axis=1) - x[dn.index].mean(axis=1)

        if name != "Gut":
            w = d[(d.visit == "Index") & d.prior.notna() & d.score.eq(0)].copy()
            w["region"] = w.study + ":" + w.site
            w["value"] = read(w)
            for block, z in [("All", w), *w.groupby("study")]:
                for mode in ["History", "Within"]:
                    stats = estimate(z, "value", "prior", ["ind"], mode == "Within")
                    if stats:
                        trans.append(
                            dict(origin=name, target="Gut", contrast=mode, scope=block, **stats)
                        )
        if name != "Skin":
            for ep in ["Follow-up", "Baseline", "Gap change"]:
                a = {i: read(v[ep]) for (i, arm), v in s.items() if arm == "Active"}
                for block, test in [
                    ("All", list(a.values())),
                    *[("GSE" + k, [v]) for k, v in a.items()],
                ]:
                    trans.append(
                        dict(origin=name, target="Skin", contrast=ep, scope=block, **skinfit(test))
                    )
        if name != "Airway":
            for time, sel in [
                ("Week 1", m.state == "Fluticasone"),
                ("Baseline", (m.state == "Baseline") & (m.arm == "Fluticasone")),
            ]:
                trans.append(
                    dict(
                        origin=name,
                        target="Airway",
                        contrast=time,
                        scope="All",
                        **welch(read(u[sel]), read(ctrl)),
                    )
                )
        for dest, other in tests.items():
            if name == dest:
                continue
            tracks.append(
                dict(
                    origin=name,
                    target=dest,
                    genes=len(genes),
                    rho=st.spearmanr(data.beta, other.beta).statistic,
                )
            )
            if name > dest:
                continue
            p = np.where(data.beta * other.beta > 0, np.maximum(data.p, other.p), 1.0)
            q = st.false_discovery_control(p)
            qc.append(
                dict(
                    first=name,
                    second=dest,
                    genes=len(genes),
                    q05=int((q < 0.05).sum()),
                    min_q=q.min(),
                )
            )
    tr = pd.DataFrame(trans)
    tr["family"] = np.where(
        tr.scope.eq("All") & tr.contrast.isin(["History", "Week 1", "Follow-up"]),
        "Transfer",
        "Other",
    )
    z = save(tr, "cross_transfer", "family")
    save(qc, "cross_conjunction")
    save(weights, "cross_weights")
    save(tracks, "cross_direction")
    print(z.query('family=="Transfer"').round(5).to_string(index=False))
    print(qc, tracks[:2])


if __name__ == "__main__":
    run()
