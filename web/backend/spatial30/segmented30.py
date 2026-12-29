from extract30 import *


def kidney():
    x = sp.load_npz(K / "renal_matrix.npz").tocsr()
    genes = pd.read_table(K / "renal_features.tsv").gene.tolist()
    obs = pd.read_pickle(K / "renal_cells.pkl.gz")
    qc = pd.read_table(R / "assay_comparisons/spatial/renal_key_qc.tsv")
    bad = set(qc.loc[qc.participant_labels > 1, "unit"])
    assert np.array_equal(x.sum(1).A1, obs.umi)
    for z, (biop, ix) in enumerate(obs[~obs.unit.isin(bad)].groupby("biopsy").groups.items()):
        v = obs.loc[ix]
        assert v.group.nunique() == 1 and v.unit.nunique() == 1
        save(
            f"KID-{z + 1:02}",
            "GEO/GSE294965",
            "Xenium",
            "Kidney",
            "Lupus nephritis" if v.group.iloc[0] == "SLE" else "Control",
            x[ix],
            genes,
            v[["x", "y"]].values,
            "cells",
            v.cell.to_numpy(),
            minimum=(10, 5),
            source="Cell centroids",
            grid="knn",
        )


def colon(k):
    p = "GEO/GSE" + k
    files = d[d.projects.eq(p)]
    info = get(k)
    for _, r in info.iterrows():
        key = r.geo_accession
        if (ROOT / key / "meta.json").exists():
            continue
        s = files[files.name.str.startswith(key + "_")]
        cname = s[s.name.str.contains("metadata")].path.iloc[0]
        fname = s[s.name.str.contains("exprMat_file")].path.iloc[0]
        pos = ["CenterX_global_px", "CenterY_global_px"]
        loc = ["CenterX_local_px", "CenterY_local_px"]
        join = ["fov", "cell_ID"]
        v = pd.read_csv(cname, usecols=join + pos + loc)
        labels = None
        if k == "234713":
            tag = Path(fname).name.split("_exprMat")[0].split("_", 1)[1]
            a = pd.read_pickle(E / "cosmx" / (tag + ".pkl"))
            a = a[a.SingleR2.notna()]
            v = a[join + ["SingleR2"]].merge(v, validate="1:1")
            labels = v.SingleR2.to_numpy()
            name = {"CD": "Crohn disease", "UC": "Ulcerative colitis", "HC": "Healthy"}[
                tag.split("_")[0]
            ]
            tissue = "Colon"
        else:
            name = r["lesion severity"] + " lesions"
            tissue = "Coronary artery"
        blocks = []
        ids = []
        for a in pd.read_csv(fname, dtype="int32", chunksize=8192):
            a = a[a.cell_ID > 0]
            ids.append(a[join])
            g = [k for k in a if k not in join and not k.startswith(("NegPrb", "SystemControl"))]
            blocks.append(csr_matrix(a[g].values))
        ids = pd.concat(ids, ignore_index=True)
        v = v.merge(ids.reset_index(), validate="1:1")
        if labels is not None:
            assert len(v) == len(labels)
        save(
            key,
            p,
            "CosMx",
            tissue,
            name,
            sp.vstack(blocks).tocsr()[v["index"].values],
            g,
            v[loc].values,
            "cells",
            labels,
            block=v.fov,
            minimum=(1, 1),
            source="Cell centroids",
            grid="knn",
            offset=v[pos].values,
        )


def hd():
    p = "GEO/GSE333244"
    q = d[d.projects.eq(p)]
    for _, r in get("333244").iterrows():
        key = r.geo_accession
        with h5py.File(
            q[q.name.str.startswith(key + "_") & q.name.str.endswith(".h5ad")].path.iloc[0]
        ) as f:
            h = f["X"]
            obs = f["obs"]
            x = csr_matrix((h["data"][:], h["indices"][:], h["indptr"][:]), shape=h.attrs["shape"])
            xy = np.c_[obs["array_col"][:], obs["array_row"][:]]
            save(
                key,
                p,
                "Visium HD",
                "Duodenum",
                r.disease,
                x,
                f["var/_index"].asstr()[:],
                xy,
                minimum=(10, 5),
                source="HD grid",
                grid="square",
            )


def tma():
    k = "349189"
    p = "GEO/GSE" + k
    files = d[d.projects.eq(p)]
    for n, (code, rows) in enumerate(get(k).groupby("xenium_acquisition_region")):
        if rows.disease.str.contains("tumor-free").all():
            continue
        q = files[files.name.str.startswith("GSE349189_" + code + "_")]
        b, g, x = matrix(q)
        v = frame(q[q.name.str.endswith("cells.parquet.gz")].path.iloc[0])
        xy = v.set_index("cell_id").loc[b, ["x_centroid", "y_centroid"]].to_numpy(dtype=float)
        save(
            f"PAR-{n + 1:02}",
            p,
            "Xenium",
            "Lung",
            "IPF" if rows.disease.nunique() == 1 else "Mixed tissue array",
            x,
            g,
            xy,
            "cells",
            minimum=(10, 5),
            source="Cell centroids",
            grid="knn",
        )


if __name__ == "__main__":
    for job in sys.argv[1:]:
        try:
            {"kidney": kidney, "hd": hd, "tma": tma}.get(job, lambda: colon(job))()
        except Exception:
            traceback.print_exc()
