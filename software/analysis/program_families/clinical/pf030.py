"""Project the locked PF030 program onto IBDome v1.0.1 without refitting its genes."""

from common import *
import statsmodels.api as sm


def cohort(db):
    # Rebuild only the identifiers, using program discovery specimen rules. The analysis does
    # not export patient or sample identifiers. Confirm by re-scoring Epi29.
    m = pd.read_sql_query(
        """select s.sample_id, s.subject_id, s.date, s.sample_type,
    s.sampling_procedure, s.tissue, u.disease
    from samples s join subjects u using(subject_id)
    where sample_type in ('RNA-seq','histopathology','Olink')
    and u.disease in ('Crohn''s disease','Ulcerative colitis')""",
        db,
    )
    day = ["subject_id", "date"]
    loc = day + ["tissue"]

    def unique(assay, keys):
        r = m[m.sample_type == assay]
        return r[~r.duplicated(keys, keep=False)].copy()

    r = unique("RNA-seq", loc)
    r = r[r.sampling_procedure.isin(["resection", "biopsy"]) & r.tissue.notna()]
    h = unique("histopathology", loc).merge(
        pd.read_sql_query("select * from data_histopathology", db), on="sample_id", validate="1:1"
    )
    h["pathology"] = np.where(
        h.disease == "Ulcerative colitis", h.modified_riley_score, h.modified_naini_cortina_score
    )
    keys = loc + ["sampling_procedure"]
    r = r.merge(h[keys + ["pathology"]].dropna(), on=keys, validate="1:1")
    s = unique("Olink", day)
    pr = pd.read_sql_query(
        "select sample_id,assay as assay,NPX as NPX from data_olink where assay in ('CXCL9','CXCL10','CXCL11')",
        db,
    )
    s = s[s.sampling_procedure == "serum"].merge(
        pr.pivot(index="sample_id", columns="assay", values="NPX").dropna(),
        on="sample_id",
        validate="1:1",
    )
    r = r.merge(s[day + ["CXCL9"]], on=day, validate="m:1")
    r["dx"] = np.where(r.disease == "Ulcerative colitis", "UC", "CD")
    r["region"] = np.where(
        r.tissue.str.startswith("ileum"),
        "ileum",
        np.where(r.tissue == "anastomosis", "anastomosis", "colorectum"),
    )
    r["nonpreferred"] = np.where(r.dx == "CD", r.region != "ileum", r.region != "colorectum")
    r = r.sort_values(day + ["nonpreferred", "sampling_procedure", "tissue"]).reset_index(drop=True)
    u = rd("all_sites").sort_values("site_idx").reset_index(drop=True)
    assert len(r) == len(u) == 263
    assert np.array_equal(r.groupby("subject_id").ngroup(), u.person)
    assert np.array_equal(r.groupby(day).ngroup(), u.day)
    for col in ["tissue", "dx", "region", "sampling_procedure", "pathology", "CXCL9"]:
        assert r[col].eq(u[col]).all() or np.allclose(r[col], u[col])
    return r.sample_id, u


def matrix():
    lock = (
        pd.read_csv(base.parent / "atlas/families.tsv", sep="\t")
        .set_index("family")
        .at["PF030", "genes"]
        .split("|")
    )
    assert len(lock) == 19
    epi = get("ibdome_panel").gene.tolist()
    assert not set(lock) & set(epi)
    with closing(sqlite3.connect(source().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        ids, u = cohort(db)
        mp = (
            pd.read_csv(root / "reference_atlas/core/ensembl.tsv", sep="\t")
            .drop_duplicates("gene", keep=False)
            .set_index("gene")
            .id
        )
        source_map = dict(db.execute("select ensg,hgnc_symbol from genes"))
        keep = {mp[g]: g for g in (lock + epi) if g in mp.index and source_map.get(mp[g]) == g}
        sql = (
            "select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ("
            + ",".join("?" * len(keep))
            + ")"
        )
        Y = pd.DataFrame(
            [{keep[k]: np.log2(1 + v) for k, v in db.execute(sql, [i, *keep])} for i in ids]
        )
    print("mapped", len(set(Y) & set(lock)), set(lock) - set(Y))
    assert np.allclose(u.tissue_score, Y[epi].mean(axis=1))
    incl = [g for g in lock if g in Y and Y[g].notna().all()]
    qc = pd.DataFrame(
        {"gene": lock, "ensg": mp.reindex(lock).values, "matched": [g in incl for g in lock]}
    )
    Y = Y.reindex(columns=lock)
    qc["sites"] = Y.notna().sum().values
    for k, m in [
        ("CD_ileum", (u.dx == "CD") & (u.region == "ileum")),
        ("UC_colorectum", (u.dx == "UC") & (u.region == "colorectum")),
        ("all", u.dx.notna()),
    ]:
        qc[k + "_nonzero"] = (Y[m] > 0).sum().values
        qc[k + "_median"] = Y[m].median().values
    save(qc, "pf030_genes")
    U = pd.concat(
        [
            u[
                [
                    "site_idx",
                    "person",
                    "day",
                    "dx",
                    "region",
                    "tissue",
                    "center",
                    "age",
                    "female",
                    "resected",
                    "ileal",
                    "pathology",
                    "IPSS",
                    "tissue_score",
                    "E_DUOX",
                    "bMIS",
                ]
            ],
            Y,
        ],
        axis=1,
    )
    U["index_visit"] = U.site_idx.isin(rd("index_site").site_idx)
    assert U.index_visit.sum() == 186 and U[U.index_visit].person.nunique() == 186
    for label, omit in [
        ("PF030", set()),
        ("no_APO", {"APOA1", "APOC3"}),
        ("no_LINC", {"LINC00278"}),
        ("trim", {"APOA1", "APOC3", "LINC00278"}),
    ]:
        use = [v for v in incl if v not in omit]
        assert len(use) >= 0.8 * (len(lock) - len(omit))
        U[label] = Y[use].mean(axis=1)
    save(U, "pf030_sites")
    return U


def fit(g, label, feature, adjust):
    cov = ["age", "female", "ileal", "resected", "Berlin"] + adjust
    a = g.assign(Berlin=g.center.eq("Berlin").astype(int))
    X = pd.DataFrame({"const": np.ones(len(g))}, index=g.index)
    for k in cov:
        Z = X.assign(**{k: a[k]})
        if np.linalg.matrix_rank(Z) == len(Z.columns):
            X = Z
    X["score"] = ss.zscore(g[feature])
    y = ss.zscore(g.pathology)
    if np.max(np.sum(X.values * np.linalg.pinv(X.values).T, axis=1)) >= 1 - 1e-8:
        return None
    m = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
    h = m.get_influence().hat_matrix_diag
    q = ss.spearmanr(g.pathology, g[feature])
    return dict(
        dx=g.dx.iloc[0],
        scope=label,
        feature=feature,
        n=len(g),
        scheme="+".join(adjust) or "clinical",
        rho=q.statistic,
        rho_p=q.pvalue,
        epi_rho=ss.spearmanr(g.tissue_score, g[feature]).statistic,
        beta=m.params.score,
        lo=m.conf_int().loc["score", 0],
        hi=m.conf_int().loc["score", 1],
        p=m.pvalues.score,
        leverage=h.max(),
        covariates="|".join(X.columns),
    )


def main():
    u = matrix()
    output = []
    other = []
    crude = []
    gene_test = []
    rng = np.random.default_rng(20370)
    for dx, m in u.groupby("dx"):
        for label, g in [
            ("Index", m[m.index_visit]),
            ("Index_ileum", m[m.index_visit & m.ileal.eq(1)]),
            ("Index_colorectum", m[m.index_visit & m.region.eq("colorectum")]),
            ("First_ileum", m[m.ileal.eq(1)].drop_duplicates("person")),
            ("First_colorectum", m[m.region.eq("colorectum")].drop_duplicates("person")),
            ("Index_ileum_biopsy", m[m.index_visit & m.ileal.eq(1) & m.resected.eq(0)]),
        ]:
            print(dx, label, len(g))
            if len(g) < 20:
                continue
            if label == "First_colorectum" and set(g.site_idx) == set(
                m[m.index_visit & m.region.eq("colorectum")].site_idx
            ):
                continue
            assert g.person.is_unique
            draws = rng.integers(len(g), size=(5000, len(g)))
            for k in ["PF030", "no_APO", "no_LINC", "trim"]:
                scores = g[k].values
                target = g.pathology.values
                statistic, pval = ss.spearmanr(scores, target)
                valid = (np.ptp(scores[draws], axis=1) > 0) & (np.ptp(target[draws], axis=1) > 0)
                U, V = [
                    ss.zscore(ss.rankdata(v[draws[valid]], axis=1), axis=1)
                    for v in (scores, target)
                ]
                ci = np.nanpercentile(np.mean(U * V, axis=1), [2.5, 97.5])
                crude.append([dx, label, k, len(g), statistic, *ci, pval, valid.sum()])
                for adj in [
                    [],
                    ["IPSS"],
                    ["IPSS", "tissue_score"],
                    ["IPSS", "tissue_score", "E_DUOX"],
                ]:
                    v = fit(g, label, k, adj)
                    if v is not None:
                        output.append(v)
            if (dx, label) in [("CD", "Index_ileum"), ("UC", "Index_colorectum")]:
                for gene in rd("pf030_genes").gene:
                    rr, pv = ss.spearmanr(g[gene], g.pathology)
                    gene_test.append([dx, label, gene, len(g), (g[gene] > 0).sum(), rr, pv])
                for center in ["Berlin", "Erlangen"]:
                    a = g[g.center == center]
                    for k in ["PF030", "trim"]:
                        rho, pv = ss.spearmanr(a[k], a.pathology)
                        other.append([dx, label, center, k, len(a), rho, pv])
    save(pd.DataFrame(other, columns="dx scope center feature n rho p".split()), "pf030_centers")
    genes = pd.DataFrame(gene_test, columns="dx scope gene n nonzero rho p".split())
    genes["q38"] = ss.false_discovery_control(genes.p)
    save(genes, "pf030_gene_tests")
    a = pd.DataFrame(crude, columns="dx scope feature n rho lo hi p valid_resamples".split())
    a["q"] = ss.false_discovery_control(a.p)
    save(a, "pf030_correlations")
    r = pd.DataFrame(output)
    ok = (
        (r.feature == "PF030")
        & (r.scheme == "IPSS+tissue_score")
        & (
            (r.scope == "Index")
            | ((r.scope == "Index_ileum") & (r.dx == "CD"))
            | ((r.scope == "Index_colorectum") & (r.dx == "UC"))
        )
    )
    assert ok.sum() == 4
    case = (
        (r.feature == "PF030")
        & (r.scheme == "IPSS")
        & (
            (r.scope == "Index")
            | ((r.scope == "Index_ileum") & (r.dx == "CD"))
            | ((r.scope == "Index_colorectum") & (r.dx == "UC"))
        )
    )
    assert case.sum() == 4
    r.loc[case, "q4"] = ss.false_discovery_control(r.loc[case, "p"])
    r.loc[ok, "q4"] = ss.false_discovery_control(r.loc[ok, "p"])
    r["q_all"] = ss.false_discovery_control(r.p)
    save(r, "pf030_models")
    print(
        r[(r.feature.isin(["PF030", "trim"])) & (r.scheme == "IPSS+tissue_score")]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
