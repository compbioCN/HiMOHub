from anatomy import *
import subprocess, re

folder = P / "program_discovery/discovery"
bulk = P / "program_discovery/evaluation/bulk"


def prepare():
    sc = (
        read(folder / "units.tsv.gz", dtype={"dx": str})
        .query(
            'p=="9fcb0b_gingiva" and cluster==lineage and cluster!="Total" and dn>=20 and depth>=10000'
        )
        .sort_values("id")
        .reset_index(drop=True)
    )
    x = sparse.load_npz(folder / "counts/9fcb0b_gingiva.npz")[sc.id.values].toarray()
    g = read(P / "reference_atlas/core/genes.tsv").gene.values[
        np.load(folder / "counts/9fcb0b_gingiva.genes.npy")
    ]
    ga = load("matched_recheck")
    X = np.log2(1 + 1e6 * x / x.sum(1)[:, None])
    idx = sc.groupby("lineage").size()
    idx = idx[idx >= 5].index
    u = pd.DataFrame(X, columns=g).groupby(sc.lineage).mean().loc[idx]
    vt = pd.DataFrame(X > 0, columns=g).groupby(sc.lineage).mean().loc[idx]
    save(u.loc[:, u.columns.isin(set(ga.gene) | {"CLU"})].reset_index(), "gingiva_26")
    exc = set(ga.gene) | set("CLU XBP1 PRDM1 SDC1 CD38".split())
    keep = np.array(
        [
            a not in exc
            and not re.search(
                "^(MT-|RP[SL][0-9]|IG[KLH]|TR[ABGD][VJ]|HBA|HBB|LINC|HLA-|MALAT1|XIST|EIF1AY|RPS4Y)",
                a,
            )
            for a in g
        ]
    )
    rows = []
    evals = []
    for lin in idx:
        hu = (u.loc[lin] - u.drop(lin).max(axis=0))[keep & (vt.loc[lin] >= 0.70)].nlargest(15)
        for gene, val in hu.items():
            rows.append([lin, gene, val])
        score = X[:, np.isin(g, hu.index)].mean(1)
        for donor, z in sc.groupby("donor"):
            for j, t in z.iterrows():
                evals.append([lin, donor, t.dx, t.lineage, score[j]])
    save(pd.DataFrame(rows, columns="lineage gene specificity".split()), "oral_sets")
    save(pd.DataFrame(evals, columns="lineage donor dx type score".split()), "oral_scores")


def readexpr(f):
    g = (bulk / "expr" / (f + ".genes")).read_text().splitlines()
    s = (bulk / "expr" / (f + ".samples")).read_text().splitlines()
    y = np.fromfile(bulk / "expr" / (f + ".f32"), dtype="<f4").reshape(len(s), len(g))
    return pd.DataFrame(y, index=s, columns=g)


def project():
    sets = load("oral_sets")
    sub = read(bulk / "contexts.tsv", dtype=str).query(
        'compartment=="Gingiva" and disease_id=="08.01"'
    )
    meta = read(bulk / "model_units.tsv", dtype=str)
    results = []
    samples = []
    for t in sub.itertuples():
        pred = readexpr(t.idx)
        p = meta[meta.idx == t.idx].reset_index(drop=True)
        assert p["sample"].nunique() == len(p) == int(t.n0) + int(t.n1)
        y = pred.loc[p["sample"]].copy()
        z = (y - y.mean()) / y.std()
        z = z.dropna(axis=1, how="any")
        z.index = p.index
        X = pd.DataFrame({"constant": 1, "case": p.arm.eq("case").astype(int)})
        if t.covariates != "none":
            assert t.covariates == "age+sex+batch"
            X["age"] = p.age.astype(float)
            X = X.join(pd.get_dummies(p[["sex", "batch"]], drop_first=True).astype(float))
        for lin, a in sets.groupby("lineage"):
            gs = a.gene[a.gene.isin(z.columns)]
            if len(gs) < 8:
                continue
            v = z[gs].mean(axis=1)
            v = (v - v.mean()) / v.std()
            targets = ["Signature"]
            if lin == "Plasma":
                targets += ["MZB1"]
            if lin == "Endothelial":
                targets += ["CLU"]
            for g in targets:
                if g != "Signature" and g not in z:
                    continue
                values = v if g == "Signature" else z[g]
                for key in ["base", "adjusted"][: 1 if g == "Signature" else 2]:
                    d = X.copy()
                    if key == "adjusted":
                        d["proxy"] = v
                    if len(d) - d.shape[1] < 5:
                        continue
                    fit = sm.OLS(values, d).fit(cov_type="HC3", use_t=True)
                    results.append(
                        [
                            t.idx,
                            t.project,
                            t.n1,
                            t.n0,
                            lin,
                            g,
                            len(gs),
                            key,
                            fit.params.case,
                            fit.bse.case,
                            *fit.conf_int().loc["case"],
                            fit.pvalues.case,
                            np.corrcoef(values, v)[0, 1],
                        ]
                    )
                for j, r in enumerate(values):
                    samples.append([t.idx, j, p.arm.iloc[j], lin, g, r, v.iloc[j]])
    out = pd.DataFrame(
        results,
        columns="idx project n1 n0 lineage gene measured model effect se lo hi p corr".split(),
    )
    out["q"] = bh(out.p)
    save(out, "gingiva_bulk")
    save(
        pd.DataFrame(samples, columns="idx specimen arm lineage gene score proxy".split()),
        "gingiva_projected",
    )
    print(
        out[out.lineage.isin(["Endothelial", "Plasma"])]
        .pivot_table(index="idx", columns=["lineage", "gene", "model"], values="effect")
        .round(2)
        .to_string()
    )


def paired():
    subprocess.run(
        [
            "Rscript",
            "-e",
            """
    r=readRDS("../../discovery_cohort/results/PD_RNA/normalized.rds")
    s=read.delim("data/oral_sets.tsv")
    g=unique(c(s$gene,"MZB1","CLU"))
    y=r$expression[match(g,r$symbol),]
    write.table(data.frame(gene=g,y),file="data/projected_36.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
    """,
        ],
        cwd=H,
        check=True,
    )
    m = read(P / "source_registry/tables/oral_assay_links.tsv")
    p = read(P / "discovery_cohort/design/samples.tsv").query('job=="PD_RNA"')
    m = m.merge(p, left_on=["rna_gsm", "batch"], right_on=["sample_id", "batch"], validate="1:1")
    d = sm.add_constant(
        pd.get_dummies(m[["arm", "age", "batch", "sex"]], drop_first=True).astype(float).to_numpy()
    )
    z = load("projected_36").set_index("gene").loc[:, m.rna_gsm].T
    z = (z - z.mean()) / z.std()
    t = load("oral_sets")
    q = pd.DataFrame({lin: z[x.gene].mean(1).to_numpy() for lin, x in t.groupby("lineage")})
    scores = load("oral_paired_cpg").set_index("ID_REF")
    y = load("oral_paired_rna").set_index("gene")
    rows = []
    strength = []
    resids = []
    for a in load("matched_recheck").itertuples():
        v = np.column_stack([scores.loc[a.probe, m.methyl_gsm], y.loc[a.gene, m.rna_gsm]])
        ds = {
            "base": d,
            "Plasma": np.column_stack([d, q.Plasma]),
            "immune": np.column_stack([d, q[["Plasma", "MonoMac", "T", "B"]]]),
            "all": np.column_stack([d, q]),
        }
        for key, X in ds.items():
            assert np.linalg.matrix_rank(X) == X.shape[1]
            A, B = (v - X @ np.linalg.lstsq(X, v, rcond=None)[0]).T
            r = np.corrcoef(A, B)[0, 1]
            if key == "base":
                assert np.isclose(a.partial_r, r)
            if a.gene == "MZB1":
                for j in range(len(A)):
                    resids.append(
                        [key, j, m.arm.iloc[j], A[j], B[j], q.Plasma.iloc[j], v[j, 0], v[j, 1]]
                    )
            df = len(m) - X.shape[1] - 1
            pv = 2 * st.t.sf(abs(r) * np.sqrt(df / (1 - r**2)), df)
            ci = np.tanh(np.arctanh(r) + np.array([-1, 1]) * 1.96 / np.sqrt(df - 1))
            strength.append([key, a.gene, a.probe, r, *ci, pv])
    y = pd.DataFrame(strength, columns="model gene probe r lo hi p".split())
    print(y[y.gene == "MZB1"].round(4).to_string(index=False))
    save(y, "partial_retest")
    save(
        pd.DataFrame(resids, columns="model i arm cpg rna plasma raw_cpg raw_rna".split()),
        "mz_partial",
    )


if __name__ == "__main__":
    prepare()
    project()
    paired()
