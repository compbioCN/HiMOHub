from support import *
import sqlite3

rng = np.random.default_rng(8924)


def genetics():
    base = read(Gr / "gene.tsv")
    cols = "gene ensembl model trait context cell_class cell_label nsnps h3 h4 gwas_p gwas_lead qtl_lead summary_matches strict_support".split()
    tab = read(Gr / "coloc.tsv.gz", usecols=cols)
    save(tab[tab.h4 >= 0.8], "genes80")
    rows = []
    for (m, tr), sub in tab.groupby(["model", "trait"]):
        for thr in [0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99]:
            z = sub[sub.h4 >= thr]
            rows.append(
                [
                    m,
                    tr,
                    thr,
                    len(z),
                    z.ensembl.nunique(),
                    z.gwas_lead.nunique(),
                    (z.gwas_lead == z.qtl_lead).sum(),
                    z.strict_support.sum(),
                    z[z.strict_support == 1].ensembl.nunique(),
                ]
            )
    save(
        pd.DataFrame(
            rows,
            columns="model trait threshold passes gene_ids variants same_lead strict strict_ids".split(),
        ),
        "thresholds",
    )
    window = tab[tab.ensembl.isin(read(Gr / "alternatives.tsv").ensembl)].copy()
    save(window, "chr5_locus")
    # Preserve number of tested contexts and base/interaction eQTL tests by stratified sampling.
    bg = base[base.coloc_test > 0].copy()
    bg["sel"] = (bg.panel104 + bg.renal12) > 0
    strata = ["coloc_test", "base_test", "interaction_test"]
    for a, n in zip(strata, [8, 4, 3]):
        bg[a + "_q"] = pd.qcut(bg[a], n, duplicates="drop", labels=False)
    null = []
    B = 5000
    cols = ["pp80", "strict_support"]
    for i, n in enumerate(cols):
        nn = np.zeros(B)
        for k, z in bg.groupby([a + "_q" for a in strata]):
            b = (z[n] > 0).sum()
            nn += rng.hypergeometric(b, len(z) - b, z.sel.sum(), size=B)
        obs = (bg.sel & (bg[n] > 0)).sum()
        print(n, obs, nn.mean(), np.mean(nn >= obs))
        null.extend([[n, j, w, obs] for j, w in enumerate(nn)])
    save(bg, "genetic_background")
    save(pd.DataFrame(null, columns="criterion iter null observed".split()), "genetic_matched")
    save(read(Gr / "summary.tsv"), "genetic_coverage")


def methyl():
    x = read(E / "methyl/gingiva.tsv.gz")
    x["q"] = st.false_discovery_control(
        np.where(x.effect_173081 * x.effect_267170 > 0, np.maximum(x.p_173081, x.p_267170), 1)
    )
    assert np.allclose(x.q, x.q_repl)
    g = read(P / "HiMOHub_step9_design/blueprint/checks/gingiva_candidates.tsv")
    assert (
        len(x) == 342119 and (x.q < 0.05).sum() == 2771 and g.probe.isin(x[x.q < 0.05].probe).all()
    )
    save(x, "gingiva_methylation")
    save(g, "gingiva_matched")
    r = x.fillna({"region": "No annotation", "island": "No annotation"})
    for field in ["region", "island"]:
        tt = r.groupby(field).apply(
            lambda z: pd.Series(
                dict(
                    tested=len(z),
                    up=sum((z.q < 0.05) & (z.effect_173081 > 0)),
                    down=sum((z.q < 0.05) & (z.effect_173081 < 0)),
                )
            ),
            include_groups=False,
        )
        print(tt)
        save(tt.reset_index(), "methyl_" + field)


def gingiva():
    u = read(R / "units.tsv")
    items = []
    with h5py.File(R / "HiMOHub.h5ad") as f:
        o = f["obs"]
        for a in u[u.project.str.contains("9fcb0b73")].itertuples():
            m = mask(a.start, a.stop)
            t = pd.DataFrame(
                {
                    k: ob(o, k, a.start, a.stop, m)
                    for k in ["arm", "donor", "disease", "tissue", "lineage"]
                }
            )
            ids = o["source_index"][a.start : a.stop][m]
            z = sparse.load_npz(R.parent / a.matrix).tocsr()[ids]
            nms = read((R.parent / a.matrix).with_name("genes.tsv"))
            assert (nms.gene == "MZB1").sum() == 1
            t["MZB1"] = z[:, nms.gene.eq("MZB1").values].toarray().ravel()
            assert (nms.gene == "CLU").sum() == 1
            t["CLU"] = z[:, nms.gene.eq("CLU").values].toarray().ravel()
            t["total"] = z.sum(1).A1
            items.append(t)
    t = pd.concat(items, ignore_index=True)
    print(
        t.groupby(["arm", "disease", "tissue"]).agg(
            n=("donor", "size"), donors=("donor", "nunique")
        )
    )
    t = t[(t.donor != "") & t.disease.isin(["normal", "periodontitis"]) & t.tissue.eq("gingiva")]
    print(t.groupby("donor").arm.nunique().value_counts())
    t = t[t.groupby("donor").arm.transform("nunique") == 1]
    z = (
        t.groupby(["arm", "donor", "lineage"])
        .agg(
            cells=("donor", "size"),
            total=("total", "sum"),
            MZB1=("MZB1", "sum"),
            CLU=("CLU", "sum"),
        )
        .reset_index()
    )
    z["cpm"] = np.log2(1 + 1e6 * z.MZB1 / z.total)
    z["CLU_log"] = np.log2(1 + 1e6 * z.CLU / z.total)
    z["fraction"] = 100 * z.cells / z.groupby("donor").cells.transform("sum")
    z["sufficient"] = (z.cells >= 20) & (z.total >= 1e4)
    save(z, "gingiva_celltypes")
    a = (
        t.groupby(["arm", "donor"])
        .size()
        .rename("named")
        .reset_index()
        .merge(z[z.lineage == "Plasma"], how="left", on=["arm", "donor"])
    )
    a["fraction"] = a.fraction.fillna(0)
    save(a, "gingiva_plasma")
    rows = []
    for field in ["fraction", "cpm", "CLU_log"]:
        b = a if field == "fraction" else a[a.sufficient == True]
        if field == "CLU_log":
            b = z[z.lineage.eq("Endothelial") & z.sufficient]
        x = b[b.arm == "case"][field]
        y = b[b.arm == "control"][field]
        tt = st.ttest_ind(x, y, equal_var=False)
        rows.append(
            [
                field,
                len(x),
                len(y),
                x.mean(),
                y.mean(),
                x.mean() - y.mean(),
                *tt.confidence_interval(),
                tt.pvalue,
            ]
        )
    print(rows)
    save(
        pd.DataFrame(
            rows, columns="variable n_case n_control mean_case mean_control effect lo hi p".split()
        ),
        "gingiva_tests",
    )


def noncoding():
    src = paths()
    z = []
    for g in src[src.name.str.contains("GSE89081|GSE352949")].itertuples():
        with gzip.open(g.path, "rt") as f:
            for l in f:
                if l.startswith("!series_matrix_table_begin"):
                    break
            d = read(
                io.StringIO("".join(l for l in f if not l.startswith("!series_matrix_table_end"))),
                index_col=0,
            )
        d = d.dropna()
        n = d.shape[1] // 2
        assert n in [5, 6]
        case = d.iloc[:, n:]
        ctrl = d.iloc[:, :n]
        tt = st.ttest_ind(case, ctrl, axis=1, equal_var=False)
        m = pd.DataFrame(
            dict(
                project=g.name.split("_")[0],
                probe=d.index,
                n=n,
                mean=d.mean(1),
                effect=case.mean(1) - ctrl.mean(1),
                lo=tt.confidence_interval().low,
                hi=tt.confidence_interval().high,
                p=tt.pvalue,
            )
        ).dropna()
        m["q"] = st.false_discovery_control(m.p)
        print(g.name, len(m), sum(m.q < 0.05), m.effect.min(), m.effect.max())
        z.append(m)
    save(pd.concat(z, ignore_index=True), "oral_nc")
    for g in src[
        src.name.str.contains("GSE189022") & src.name.str.contains("miRNA.mature|circRNA")
    ].itertuples():
        name = "circRNA" if "circRNA" in g.name else "miRNA"
        x = read(g.path, index_col=0).iloc[:, -6:]
        assert x.columns.is_unique and [name[:1] for name in x] == list("AABBCC")
        y = np.log2(1 + 1e6 * x / x.sum())
        d = y.iloc[:, 4:].mean(1)
        t = pd.DataFrame(
            dict(
                feature=x.index,
                n_detected=(x > 0).sum(1),
                mean=y.mean(1),
                positive=y.iloc[:, 0:2].mean(1) - d,
                negative=y.iloc[:, 2:4].mean(1) - d,
            )
        )
        print(name, len(t), sum(t.n_detected >= 4))
        save(t, "oral_" + name)
        save(
            pd.DataFrame(
                dict(
                    sample=x.columns,
                    detected=(x > 0).sum(0),
                    covered=(x >= 5).sum(0),
                    total_features=len(x),
                    library=x.sum(0),
                )
            ),
            "detected_" + name,
        )


def secondary():
    z = P / "HiMOHub_step5/bridge"
    db = sqlite3.connect(
        (P / "HiMOHub_phase3_final/HiMOHub_atlas.sqlite").as_uri() + "?mode=ro&immutable=1",
        uri=True,
    )
    t = pd.read_sql_query("select * from measurement where id in (437,438) and feature='CLUS'", db)
    t["case"] = t.id.map({437: "Aggressive", 438: "Chronic"})
    t["reference"] = "Healthy"
    t["q"] = t.fdr
    x = read(z / "saliva_specificity.tsv").query('gene=="CLU"')
    save(pd.concat([t, x])[["case", "reference", "effect", "lo", "hi", "p", "q"]], "saliva_clu")
    for a, b in [("oral_metabolites", "saliva_metabolites"), ("lipid_classes", "gingiva_lipids")]:
        save(read(z / (a + ".tsv")), b)
    save(read(E / "extended/tables/HOMIM_rank_check.tsv"), "oral_microbes")
    save(
        read(E / "metabolite/evidence.tsv.gz").query('project=="MetaboLights/MTBLS16284"'),
        "saliva_nmr",
    )
    save(read(E / "rescue/secondary_diversity.tsv"), "oral_fungi")
    save(read(E / "rescue/secondary_samples.tsv"), "oral_fungi_samples")
    save(read(E / "rescue/work/PMC8418087__KO.de.tsv.gz"), "oral_ko")
    save(read(E / "rescue/work/PMC8418087__KO_p01.de.tsv.gz"), "oral_ko_check")
    r = P / "HiMOHub_step7/multi/frozen"
    sk = read(r / "spatial_scores.tsv.gz").query(
        'program=="SK1" and model in ["P237","P426","P689"]'
    )
    save(
        sk.pivot(index=["model", "source_unit"], columns="arm", values="score").reset_index(),
        "visium_skin_program",
    )
    save(read(r / "skin_moran.tsv").query('program=="SK1"'), "skin_moran")
    save(read(Pr / "LN_glomerulus.tsv"), "kidney_cross")
    save(read(Pr / "if_effects.tsv"), "spatial_protein")


if __name__ == "__main__":
    for a in sys.argv[1:] or ["gingiva", "noncoding", "secondary", "methyl", "genetics"]:
        globals()[a]()
