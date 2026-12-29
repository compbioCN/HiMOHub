"""Condition atlas scores on clinical data, serum IPSS and tissue immune burden.
Use all eligible scores to predict the histology of the omitted centre.
Participant and sample IDs are not exported."""

from analyses import *
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler

immune = ["PF004", "PF009", "PF011"]
proxy = ["PTPRC", "EPCAM", "CD68"]
base = ["age", "female", "ileal", "resected", "IPSS"] + immune + proxy


def recover():
    sys.path.insert(0, str(prev))
    import pf030 as pf

    with pf.closing(
        pf.sqlite3.connect(pf.source().as_uri() + "?mode=ro&immutable=1", uri=True)
    ) as db:
        ids, u = pf.cohort(db)
        mp = (
            read(top / "reference_atlas/core/ensembl.tsv")
            .drop_duplicates("gene", keep=False)
            .set_index("gene")
            .id
        )
        source_map = dict(db.execute("select ensg,hgnc_symbol from genes"))
        keep = {
            mp[g]: g
            for g in sorted(set(sum(gene_sets.values(), []) + proxy))
            if g in mp.index and source_map.get(mp[g]) == g
        }
        sql = (
            "select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ("
            + ",".join("?" * len(keep))
            + ")"
        )
        Y = pd.DataFrame(
            [{keep[k]: np.log2(1 + v) for k, v in db.execute(sql, [i, *keep])} for i in ids]
        )
    assert Y[proxy].notna().all().all()
    w = read(data / "ibdome_scores.tsv")
    assert np.allclose(w.site_idx, u.site_idx)
    for g in proxy:
        w[g] = Y[g]
    mapping = read(data / "ibdome_mapping.tsv")
    exclude = set(
        sum([gene_sets[q] for q in immune], []) + proxy + ["UTY", "ZFY", "TTTY14", "USP9Y"]
    )
    eligible = []
    genes = []
    for r in mapping.itertuples():
        k = r.program
        if k not in w.columns or k in immune:
            continue
        usable = [g for g in r.genes.split("|") if g not in exclude]
        assert len(usable) >= 6
        genes.append([k, names[k], len(usable), "|".join(usable)])
        eligible.append(k)
        w[k] = Y[usable].mean(1)
    save(pd.DataFrame(genes, columns="program lead size included".split()), "conditional_genes")
    w = w[w.index_visit].copy()
    w["Berlin"] = w.center.eq("Berlin").astype(int)
    w = w[["site_idx", "dx", "center", "pathology", "Berlin"] + base + eligible]
    assert w.shape[0] == 186 and w.notna().all().all()
    save(w, "conditional_input")
    return w, eligible


def test(u, eligible):
    output = []
    points = []
    for dx, g in u.groupby("dx"):
        C = sm.add_constant(g[base + ["Berlin"]])
        y = ss.zscore(g.pathology)
        for k in eligible:
            X = C.assign(program=ss.zscore(g[k]))
            assert np.linalg.matrix_rank(X) == X.shape[1]
            m = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
            output.append(
                [
                    dx,
                    k,
                    names[k],
                    len(g),
                    m.params.program,
                    *m.conf_int().loc["program"],
                    m.pvalues.program,
                ]
            )
            points.append(
                pd.DataFrame(
                    dict(
                        dx=dx,
                        site_idx=g.site_idx,
                        program=k,
                        x=sm.OLS(X.program, C).fit().resid,
                        y=sm.OLS(y, C).fit().resid,
                    )
                )
            )
    out = pd.DataFrame(output, columns="dx program lead n beta lo hi p".split())
    out["q"] = fdr(out.p)
    save(out, "conditional_associations")
    save(pd.concat(points), "conditional_points")
    cd, uc = [out[out.dx == d].set_index(["program", "lead"]) for d in ["CD", "UC"]]
    z = cd.join(uc, lsuffix="_CD", rsuffix="_UC")
    z["p_joint"] = joint(cd.p, uc.p, cd.beta, uc.beta)
    z["q_joint"] = fdr(z.p_joint)
    z = z.reset_index().sort_values("q_joint")
    save(z, "conditional_joint")
    print(z.head(8).round(5).to_string())


def compare(w, eligible):
    # Within disease, no test subject is used for scaling, tuning or selection.
    # Candidate products link each residual program to each immune score.
    pred = []
    effects = []
    for dx, g in w.groupby("dx"):
        for center, hold in g.groupby("center"):
            train = g[g.center != center]
            X = g[base + eligible]
            s = StandardScaler().fit(X.loc[train.index])
            X = pd.DataFrame(s.transform(X), columns=X.columns, index=X.index)
            products = pd.DataFrame({a + "*" + b: X[a] * X[b] for a in eligible for b in immune})
            X = X.join(products)
            YY = hold[["site_idx", "dx", "center", "pathology"]].copy()
            for label, terms in [
                ("immune", base),
                ("additive", base + eligible),
                ("products", list(X.columns)),
            ]:
                x = X.loc[train.index, terms]
                y = train.pathology.values
                scaler = StandardScaler().fit(x)
                model = RidgeCV(alphas=np.logspace(-2, 4, 31)).fit(scaler.transform(x), y)
                YY[label] = model.predict(scaler.transform(X.loc[hold.index, terms]))
                effects.extend(
                    [[dx, center, label, model.alpha_, k, v] for k, v in zip(terms, model.coef_)]
                )
            pred.append(YY)
    save(
        pd.DataFrame(effects, columns="dx heldout model penalty term coefficient".split()),
        "conditional_coefficients",
    )
    output = pd.concat(pred)
    save(output, "conditional_predictions")
    records = []
    for (dx, c), g in list(output.groupby(["dx", "center"])) + [
        ((dx, "Pooled"), g) for dx, g in output.groupby("dx")
    ]:
        for m1, m2 in [("immune", "additive"), ("additive", "products")]:
            e1 = (g.pathology - g[m1]).abs()
            e2 = (g.pathology - g[m2]).abs()
            diff = e1 - e2
            b = ss.ttest_1samp(diff, 0)
            records.append(
                [
                    dx,
                    c,
                    m1,
                    m2,
                    len(g),
                    e1.mean(),
                    e2.mean(),
                    diff.mean(),
                    *b.confidence_interval(),
                    b.pvalue,
                    *ss.spearmanr(g.pathology, g[m2]),
                ]
            )
    z = pd.DataFrame(
        records, columns="dx center base model n mae_1 mae_2 gain lo hi p rho rho_p".split()
    )
    z["q"] = fdr(z.p)
    z["rho_q"] = fdr(z.rho_p)
    print(z.round(4).to_string())
    save(z, "conditional_holdout")


if __name__ == "__main__":
    data0, eligible = recover()
    test(data0, eligible)
    compare(data0, eligible)


def combined(out, name):
    data0 = []
    for (k, i), g in out.groupby(["program", "modifier"]):
        assert len(g) == 2
        precision = 1 / g.se**2
        beta = (g.beta * precision).sum() / precision.sum()
        sem = 1 / np.sqrt(precision.sum())
        # Estimate the pooled sampling variance, use conservative minimum residual df.
        df = int(g.df.min())
        hw = ss.t.ppf(0.975, df) * sem
        p = 2 * ss.t.sf(abs(beta / sem), df)
        gap = g.iloc[1].beta - g.iloc[0].beta
        gap_se = np.sqrt((g.se**2).sum())
        pgap = 2 * ss.t.sf(abs(gap / gap_se), df)
        data0.append([k, names[k], i, beta, beta - hw, beta + hw, p, gap, pgap])
    co = pd.DataFrame(data0, columns="program lead modifier beta lo hi p gap_uc_cd p_gap".split())
    co["q"] = fdr(co.p)
    co["q_gap"] = fdr(co.p_gap)
    save(co.sort_values("q"), name)
    print(co.nsmallest(5, "q").round(5).to_string())
    print(co.nsmallest(3, "q_gap").round(5).to_string())


def interactions():
    u = read(data / "conditional_input.tsv")
    eligible = read(data / "conditional_genes.tsv").program.to_list()
    rows = []
    for dx, g in u.groupby("dx"):
        C = sm.add_constant(g[base + ["Berlin"]])
        y = ss.zscore(g.pathology)
        for k in eligible:
            X = C.assign(program=ss.zscore(g[k]))
            for i in ["main"] + immune:
                q = X if i == "main" else X.assign(product=X.program * ss.zscore(g[i]))
                m = sm.OLS(y, q).fit(cov_type="HC3", use_t=True)
                b = q.columns[-1]
                assert np.linalg.matrix_rank(q) == q.shape[1]
                rows.append(
                    [
                        dx,
                        k,
                        i,
                        len(g),
                        m.df_resid,
                        m.params[b],
                        m.bse[b],
                        *m.conf_int().loc[b],
                        m.pvalues[b],
                    ]
                )
    out = pd.DataFrame(rows, columns="dx program modifier n df beta se lo hi p".split())
    for mod, tag in [(out.modifier.eq("main"), "main"), (out.modifier.ne("main"), "product")]:
        s = out[mod].copy()
        s["q"] = fdr(s.p)
        save(s, "conditional_" + tag)
        combined(s, "conditional_meta_" + tag)


if __name__ == "__main__":
    interactions()
