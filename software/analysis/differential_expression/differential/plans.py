from design import *


def create():
    data = readall()
    # Reuse program discovery named-cohort dictionary for each existing arm.
    old = read(G / "units.tsv.gz")
    old = old[old.cluster.eq("Total")]
    b = read(G / "de.tsv")
    ad = read(G / "abundance.tsv")
    prim = {}
    models = []
    for (p, dx), t in b.groupby(["p", "dx"]):
        c = old[old.p.eq(p) & old.dx.isin(["Ref", dx])]
        assert c.donor.is_unique and c.modality.nunique() == 1 and c.project.nunique() == 1
        i = int(I.at[c.project.iloc[0], "id"])
        key = p + "__" + dx
        prim[key] = dict(
            id=i,
            key=key,
            case=dxlabels[dx],
            ref="Study controls",
            mode=c.modality.iloc[0],
            tissue=c.tissue.iloc[0],
            paired=False,
            evidence="Primary donor comparison",
            block=c.block.iloc[0],
            n_case=int(c.dx.eq(dx).sum()),
            n_ref=int(c.dx.eq("Ref").sum()),
            profiles=int(c.n.astype(int).sum()),
            is_discovery=True,
            site="",
            code=dx,
        )
        for row in t.itertuples():
            models.append(
                dict(
                    key=row.tag,
                    cid=key,
                    cluster=row.cluster,
                    n_case=int(row.case),
                    n_ref=int(row.ref),
                    profiles=int(row.profiles),
                    paired=0,
                    genes=int(row.genes),
                    hits=int(row.hits),
                    covariates=row.covariates,
                    is_discovery=True,
                )
            )
    write(pd.DataFrame(prim.values()), D / "primary.tsv")
    write(pd.DataFrame(models), D / "primary_de.tsv")
    out = []
    new = []
    els = []
    for r in ad[ad.denominator.eq("prop")].itertuples():
        k = r.p + "__" + r.dx
        assert k in prim
        out.append(
            dict(
                cid=k,
                cluster=r.cluster,
                n_case=int(r.case),
                n_ref=int(r.n) - int(r.case),
                case_mean=float(r.mean1),
                ref_mean=float(r.mean0),
                effect=float(r.beta),
                lo=float(r.lo),
                hi=float(r.hi),
                p=float(r.pval),
                original_q=float(r.q),
                method="Robust linear model (HC3)",
                is_discovery=True,
            )
        )
    skip = (set(range(1, 42)) - {10, 11, 12, 18, 27, 29}) | {259}
    candidates = data[
        ~data.id.isin(skip)
        & data.donor.ne("")
        & data.tissue.ne("")
        & data.scale.eq("counts")
        & data.treatment.ne("Post")
        | ((data.id == 68) & data.donor.ne("") & data.scale.eq("counts"))
    ].copy()
    for j, ((i, tissue, mode), a) in enumerate(candidates.groupby(["id", "tissue", "modality"])):
        if a.donor.nunique() < 6:
            continue
        for e, vals in extra(a):
            cid = "x%03d_%03d_%s" % (i, j, e["code"])
            meta = vals[["donor", "group", "sid"]].drop_duplicates().set_index("sid").sort_index()
            assert len(meta) == meta.index.nunique() and (
                e["paired"] or not meta.donor.duplicated().any()
            )
            n_case = meta.group.sum()
            n_ref = len(meta) - n_case
            new.append(
                dict(
                    key=cid,
                    id=i,
                    tissue=tissue,
                    mode=mode,
                    n_case=n_case,
                    n_ref=n_ref,
                    profiles=vals.n.sum(),
                    block=a.block.iloc[0],
                    is_discovery=False,
                    **e,
                )
            )
            tmp = D / "specs"
            tmp.mkdir(exist_ok=True)
            vals.to_pickle(tmp / (cid + ".pkl"))
            C = pd.concat(
                [
                    vals.groupby(["sid", g]).n.sum().unstack(fill_value=0)
                    for g in ("cluster", "lineage")
                ],
                axis=1,
            )
            C["Total"] = vals.groupby("sid").n.sum()
            assert C.Total.sum() == vals.n.sum()
            # All eligible donors define the denominator. A missing cell population contributes a true zero.
            for c in C.columns:
                if c == "Total":
                    continue
                par = "Total" if level(c) == "class" else clust.at[c, "lineage"]
                keep = C.index[C[par] >= 100]
                m = meta.loc[keep]
                if e["paired"]:
                    m = m[m.donor.isin(m.donor.value_counts().loc[lambda t: t.eq(2)].index)]
                    if len(m) < 10:
                        continue
                if min(m.group.sum(), len(m) - m.group.sum()) < 3:
                    continue
                if m.loc[C.loc[m.index, c].ge(5)].donor.nunique() < min(5, m.donor.nunique()):
                    continue
                q = 100 * C.loc[m.index, c] / C.loc[m.index, par]
                y = m.assign(f=q)
                yy, xx = (y[y.group == g].set_index("donor").f.sort_index() for g in [1, 0])
                if e["paired"]:
                    assert yy.index.equals(xx.index)
                    s = yy - xx
                    se = s.std(ddof=1) / np.sqrt(len(s))
                    df = len(s) - 1
                    method = "Paired t test"
                else:
                    e1 = yy.var(ddof=1) / len(yy)
                    e0 = xx.var(ddof=1) / len(xx)
                    se = np.sqrt(e1 + e0)
                    method = "Welch t test"
                    if se < 1e-12:
                        continue
                    df = (e1 + e0) ** 2 / (e1**2 / (len(yy) - 1) + e0**2 / (len(xx) - 1))
                if se < 1e-12:
                    continue
                co = yy.mean() - xx.mean()
                delta = stats.t.ppf(0.975, df) * se
                pv = stats.t.sf(abs(co) / se, df) * 2
                out.append(
                    dict(
                        cid=cid,
                        cluster=c,
                        n_case=len(yy),
                        n_ref=len(xx),
                        case_mean=yy.mean(),
                        ref_mean=xx.mean(),
                        effect=co,
                        lo=co - delta,
                        hi=co + delta,
                        p=pv,
                        original_q=np.nan,
                        method=method,
                        is_discovery=False,
                    )
                )
                els.append(
                    dict(
                        key=cid,
                        cluster=c,
                        nonzero=int((C.loc[m.index, c] > 0).sum()),
                        denominator=par,
                        donors=int(m.donor.nunique()),
                    )
                )
    new = pd.DataFrame(new)
    write(new, D / "new.tsv")
    write(pd.DataFrame(els), D / "abundance_support.tsv")
    ad = pd.DataFrame(out)
    ad["q"] = ad.groupby("cid").p.transform(lambda x: stats.false_discovery_control(x.values))
    write(ad.sort_values(["cid", "q", "p"]), D / "abundance.tsv")
    audit = []
    for pr, r in I.iterrows():
        x = data[data.project == pr]
        b = x[x.donor.ne("")]
        c = b[b.tissue.ne("")]
        d = c[c.reference_class.isin(["case", "control"]) & c.treatment.ne("Post")]
        a = (
            d.groupby(["tissue", "modality", "reference_class"])
            .donor.nunique()
            .unstack(fill_value=0)
            .reindex(columns=["case", "control"], fill_value=0)
        )
        best = int(a.min(axis=1).max()) if len(a) else 0
        if not len(b):
            reason = "No reliable donor identifier is linked to the named profiles."
        elif not len(c):
            reason = "Linked donors have no resolved specimen site."
        elif not len(d):
            reason = "No study-defined case and reference labels for linked donors at this site."
        elif not d.reference_class.eq("control").any():
            reason = "No independent control group with donor identifiers and matching specimen metadata."
        elif not d.reference_class.eq("case").any():
            reason = "No matching disease group with donor identifiers."
        elif best < 3:
            reason = (
                "Fewer than three donors in at least one group within each tissue and technology."
            )
        else:
            reason = "No eligible donor comparison after filtering clinical groups, cell counts and measured depth."
        audit.append(
            dict(
                id=int(r.id),
                project=pr,
                profiles=int(r.profiles),
                donors=b.donor.nunique(),
                linked=int(b.n.sum()),
                matched_donors=c.donor.nunique(),
                minimum_arm=best,
                reason=reason,
            )
        )
    write(pd.DataFrame(audit).sort_values("id"), D / "screen.tsv")
    print(
        "primary",
        len(prim),
        "new",
        len(new),
        "abundance",
        len(ad),
        "new models in",
        len(new.id.unique()),
        "projects",
    )
    print(new[["key", "case", "ref", "n_case", "n_ref"]].to_string(index=False))


if __name__ == "__main__":
    create()
