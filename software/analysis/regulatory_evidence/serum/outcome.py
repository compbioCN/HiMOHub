from parts import *
import os

sys.path.insert(0, str(prev.parent))
import gut_tx


def summarize(y, v):
    t = st.ttest_ind(y, v, equal_var=False)
    return dict(
        mean=np.mean(y) - np.mean(v),
        lo=t.confidence_interval().low,
        hi=t.confidence_interval().high,
        p=t.pvalue,
    )


targets = ["DUOX2", "MZB1"]


def therapy():
    rows = []
    vals = []
    cross = []
    for dx, active, placebo in [("UC", "A16", "A15"), ("CD", "A258", "A259")]:
        X = gut_tx.matrix(dx)
        u = gut_tx.members.query("model in [@active,@placebo]")
        s = u.pivot(index=["model", "pair", "response"], columns="arm", values="sid").reset_index()
        assert u.sid.is_unique
        x = X[targets]
        assert x.columns.is_unique
        b = x.loc[s.control]
        x = (x - b.mean()) / b.std()
        a = s.model.eq(active)
        r = s.response.isin(["Y", "responder"])
        z = pd.DataFrame(dict(dx=dx, arm=np.where(a, "Treated", "Placebo"), resp=r))
        for k in targets:
            z["pre" + k] = s.control.map(x[k])
            z["post" + k] = s.case.map(x[k])
            z[k] = z["post" + k] - z["pre" + k]
            for test, y1, y0 in [("allocation", a, ~a), ("response", a & r, a & ~r)]:
                val = summarize(z[k][y1], z[k][y0])
                rows.append(dict(dx=dx, test=test, gene=k, n1=sum(y1), n0=sum(y0), **val))
        assert z.notna().all().all()
        for arm, w in z.groupby("arm"):
            rho, p = st.spearmanr(w.DUOX2, w.MZB1)
            cross.append(dict(dx=dx, arm=arm, n=len(w), rho=rho, p=p))
        vals.append(z)
    s = pd.DataFrame(rows)
    s["q"] = st.false_discovery_control(s.p)
    print(s.round(4).to_string(index=False))
    save(s, "Induction")
    t = pd.DataFrame(cross)
    t["q"] = st.false_discovery_control(t.p)
    save(t, "ResponseCorrelation")
    print(t.round(4).to_string(index=False))
    save(pd.concat(vals), "therapy_points")


def external():
    sys.path.insert(0, str(R / "program_discovery/evaluation"))
    import modules as m

    d = m.D
    contexts = read("contexts", d)
    rows = []
    cc = []
    for r in contexts[
        contexts.disease_id.isin([2.01, 2.02])
        & contexts.compartment.isin(["Intestine_unspecified", "Colon", "Rectum", "Ileum"])
    ].itertuples():
        i = str(r.idx)
        ge, meta, Z, X, _, std = m.load(i)
        assay = dict(
            idx=i,
            project=r.project,
            block=r.block,
            dx="CD" if r.disease_id == 2.01 else "UC",
            n=r.n1 + r.n0,
            n1=r.n1,
            n0=r.n0,
            site=r.compartment,
            group=r.group1,
            control=r.group0,
        )
        for gene in G:
            if gene not in ge:
                continue
            y = Z[:, ge.get_loc(gene)]
            rows.append(dict(**assay, gene=gene, **m.effect(y, X, r.covariates == "pair")))
        if not set(targets) <= set(ge):
            continue
        a = np.array([item["arm"] == "case" for item in meta])
        for arm, key in [(a, "case"), (~a, "reference")]:
            if arm.sum() < 8:
                continue
            x, y = [Z[arm, ge.get_loc(k)] for k in targets]
            rho, p = st.spearmanr(x, y)
            if np.isfinite(rho):
                cc.append(dict(**assay, arm=key, count=len(x), rho=rho, p=p))
    w = pd.DataFrame(rows).sort_values(["n", "idx"], ascending=[False, True])
    w["used"] = ~w.duplicated(["block", "gene"])
    w["q"] = st.false_discovery_control(w.p)
    save(w, "ExternalAll")
    summ = []
    for k, u in w[w.used].groupby("gene"):
        if len(u) < 3:
            continue
        t = st.ttest_1samp(u.effect, 0)
        summ.append(
            dict(
                gene=k,
                sources=len(u),
                cases=u.n1.sum(),
                reference=u.n0.sum(),
                mean=u.effect.mean(),
                lo=t.confidence_interval().low,
                hi=t.confidence_interval().high,
                p=t.pvalue,
            )
        )
    s = pd.DataFrame(summ)
    s["q"] = st.false_discovery_control(s.p)
    save(s, "ExternalSummary")
    print(s.sort_values("q").head(14).round(5).to_string(index=False))
    z = pd.DataFrame(cc).sort_values(["count", "idx"], ascending=[False, True])
    z["used"] = ~z.duplicated(["block", "arm"])
    save(z, "ExternalCoexpression")
    rr = []
    for arm, x in z[z.used].groupby("arm"):
        t = st.ttest_1samp(x.rho, 0)
        rr.append(
            dict(
                arm=arm,
                n=x["count"].sum(),
                sources=len(x),
                positive=int((x.rho > 0).sum()),
                mean=x.rho.mean(),
                lo=t.confidence_interval().low,
                hi=t.confidence_interval().high,
                p=t.pvalue,
            )
        )
    w = pd.DataFrame(rr)
    w["q"] = st.false_discovery_control(w.p)
    save(w, "Coexpression")
    print(w)


if __name__ == "__main__":
    external()
    therapy()
