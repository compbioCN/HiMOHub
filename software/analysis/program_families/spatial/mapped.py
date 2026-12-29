from oralbulk import *


def project_map():
    sc = (
        read(folder / "units.tsv.gz", dtype={"dx": str})
        .query('p=="9fcb0b_gingiva" and cluster==lineage and cluster!="Total"')
        .sort_values("id")
        .reset_index(drop=True)
    )
    x = sparse.load_npz(folder / "counts/9fcb0b_gingiva.npz")[sc.id.values].toarray()
    g = read(P / "reference_atlas/core/genes.tsv").gene.values[
        np.load(folder / "counts/9fcb0b_gingiva.genes.npy")
    ]
    out = sc[["lineage", "donor", "batch"]].copy()
    out["arm"] = np.where(sc.dx == "08.01", "case", "control")
    out["total"] = x.sum(1)
    out["n"] = sc.dn
    assert out.n.sum() == 61897
    panel = load("oral_by_lineage")
    genes = sorted(set(panel.columns[6:]) & set(g))
    out[genes] = pd.DataFrame(x, columns=g)[genes]
    save(out, "gingiva_mapped")
    parts = mix(
        out, "lineage", "arm", genes, unit="donor", denom="total", case="case", B=2500, seed=18942
    )
    print(
        parts.query(
            'gene in ["MZB1","CLU"] and term in ["Total","Composition","State","Plasma_mix","Plasma_state","Endothelial_state"]'
        ).round(2)
    )
    save(parts, "gingiva_parts")


def retest():
    m = read(P / "source_registry/tables/oral_assay_links.tsv")
    p = read(P / "discovery_cohort/design/samples.tsv").query('job=="PD_RNA"')
    m = m.merge(p, left_on=["rna_gsm", "batch"], right_on=["sample_id", "batch"], validate="1:1")
    d = sm.add_constant(
        pd.get_dummies(m[["arm", "age", "batch", "sex"]], drop_first=True).astype(float).to_numpy()
    )
    z = load("projected_36").set_index("gene").loc[:, m.rna_gsm].T
    z = (z - z.mean()) / z.std()
    t = load("oral_sets").query("lineage=='Plasma'").gene.to_list()
    print(z[t].isna().sum())
    t = [g for g in t if z[g].notna().all()]
    v = load("mz_partial").query("model=='base'")[["raw_cpg", "raw_rna"]].values

    def partial(gs, ids):
        X = np.column_stack([d, z[gs].mean(1)])[ids]
        y = v[ids]
        A, B = (y - X @ np.linalg.lstsq(X, y, rcond=None)[0]).T
        return np.corrcoef(A, B)[0, 1]

    ids = np.arange(36)
    rows = [["Omit marker", g, partial([a for a in t if g != a], ids)] for g in t]
    rows += [["Omit sample", str(i), partial(t, ids[ids != i])] for i in ids]
    rows += [["Split", str(i), partial(t[i::2], ids)] for i in range(2)]
    y = pd.DataFrame(rows, columns=["kind", "omitted", "r"])
    print(y.groupby("kind").r.agg(["min", "max"]))
    save(y, "sensitivity_mz")


if __name__ == "__main__":
    retest()
    project_map()
