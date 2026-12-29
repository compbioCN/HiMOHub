from anatomy import *
import sqlite3


def meth():
    xids = []
    for acc in ["GSE173081", "GSE267170"]:
        y = read(
            E / f"methyl/models/{acc}_GPL21145.tsv.gz", usecols=["probe", "effect", "p"]
        ).set_index("probe")
        assert y.index.is_unique
        xids.append(y.add_suffix("_" + acc))
    q = pd.concat(xids, axis=1, join="inner")
    q["q_agree"] = bh(
        np.where(
            q.effect_GSE173081 * q.effect_GSE267170 > 0, np.maximum(q.p_GSE173081, q.p_GSE267170), 1
        )
    )
    con = sqlite3.connect(
        (P / "study_harmonization/HiMOHub_atlas.sqlite").as_uri() + "?mode=ro", uri=True
    )
    b = pd.read_sql_query(
        "SELECT feature AS probe, gene, effect AS partial_r,fdr AS paired_q FROM measurement WHERE id=235",
        con,
    )
    meta = con.execute("SELECT project, modality, n1 FROM comparison WHERE id=235").fetchone()
    con.close()
    r = q[q.q_agree < 0.05].merge(
        b[b.paired_q < 0.05], right_on="probe", left_index=True, validate="1:1"
    )
    assert sorted(r.probe) == sorted(load("gingiva_matched").probe)
    print(
        meta,
        len(q),
        sum(q.q_agree < 0.05),
        len(b),
        sum(b.paired_q < 0.05),
        len(r),
        r.gene.nunique(),
    )
    save(r, "matched_recheck")


def cells():
    matched = load("matched_recheck")
    genes = sorted(
        set(matched.gene)
        | set(
            "CLU XBP1 PRDM1 JCHAIN SDC1 CD38 IGKC MS4A1 CD79A IRF4 DERL3 BHLHA15 TNFRSF17 CD3D C1QB C1QC IL1B FCER1G PECAM1 VWF SPARCL1 SELP CXCL12 CXCL8 KRT14 PTPRC CD68 IGHA1 IGHG1 IGHG2 IGHG3 IGHG4".split()
        )
    )
    pieces = []
    with h5py.File(R / "HiMOHub.h5ad") as f:
        o = f["obs"]
        for a in (
            read(R / "units.tsv")
            .query('project.str.contains("9fcb0b73")', engine="python")
            .itertuples()
        ):
            m = mask(a.start, a.stop)
            t = pd.DataFrame(
                {
                    k: ob(o, k, a.start, a.stop, m)
                    for k in [
                        "arm",
                        "donor",
                        "disease",
                        "tissue",
                        "lineage",
                        "label",
                        "cluster",
                        "subtype",
                    ]
                }
            )
            ids = o["source_index"][a.start : a.stop][m]
            z = sparse.load_npz(R.parent / a.matrix).tocsr()[ids]
            nms = read((R.parent / a.matrix).with_name("genes.tsv"))
            t["total"] = z.sum(1).A1
            loc = nms.reset_index().groupby("gene")["index"].first()
            keys = [k for k in genes if k in loc.index]
            t[keys] = z[:, loc.loc[keys].values].toarray()
            pieces.append(t)
    x = pd.concat(pieces)
    x = x[(x.donor != "") & x.disease.isin(["normal", "periodontitis"]) & x.tissue.eq("gingiva")]
    x = x[x.groupby("donor").arm.transform("nunique") == 1].copy()
    assert len(x) == 61897 and x.donor.nunique() == 25
    z = read(P / "program_discovery/discovery/specimens.tsv").query("region=='gingiva'")
    x = x.merge(z[["region", "donor", "batch", "age_num", "sex"]], on="donor", validate="m:1")
    genes = [k for k in genes if k in x and not x[k].isna().any()]
    print(
        x.query("lineage=='Plasma'")
        .groupby(["arm", "cluster", "label"])
        .agg(
            n=("donor", "size"),
            nd=("donor", "nunique"),
            MZB1=("MZB1", "sum"),
            JCHAIN=("JCHAIN", "sum"),
            umi=("total", "median"),
        )
        .to_string()
    )
    x["n"] = 1
    x["modal"] = x.lineage.where(
        x.lineage.isin(["Plasma", "Endothelial", "MonoMac", "Epithelial", "T", "B", "Fibroblast"]),
        "Rest",
    )
    save(
        x[x.lineage.isin(["Plasma", "Endothelial"])].drop(columns=["age_num", "sex"]),
        "oral_selected",
    )
    out = (
        x.groupby(["arm", "donor", "batch", "lineage", "cluster", "subtype"])[
            ["total", "n"] + genes
        ]
        .sum()
        .reset_index()
    )
    save(out, "oral_by_cluster")
    bulk = (
        x.groupby(["arm", "donor", "batch", "lineage"])[["total", "n"] + genes].sum().reset_index()
    )
    save(bulk, "oral_by_lineage")
    li = []
    for label, smask, k in [
        ("full", x, "lineage"),
        ("major", x, "modal"),
        ("Williams", x[x.batch.eq("Williams")], "lineage"),
        ("subtype", x, "cluster"),
    ]:
        y = smask.groupby(["donor", "arm", k])[["total"] + genes].sum().reset_index()
        part = mix(
            y,
            k,
            "arm",
            genes,
            unit="donor",
            denom="total",
            case="case",
            B=2500 if k != "cluster" else 500,
            seed=18942,
        )
        if k == "cluster":
            part = part[part.term.isin(["Composition", "State", "Total"])]
        part["model"] = label
        li.append(part)
    save(pd.concat(li, ignore_index=True), "oral_decomposition")


if __name__ == "__main__":
    meth()
    cells()
