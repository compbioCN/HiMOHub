from extract import *

C = D / "cosmx"
C.mkdir(exist_ok=True)
anno = pd.read_csv(d[d.name.eq("GSE234713_CosMx_annotation.csv.gz")].path.iloc[0]).set_index("id")


def read():
    matched = 0
    for r in d[d.projects.eq("GEO/GSE234713") & d.name.str.contains("metadata")].itertuples():
        tag = r.name.split("_metadata_")[0]
        factor = tag.split("_", 1)[1]
        f = C / (factor + ".pkl")
        if f.exists():
            matched += len(pd.read_pickle(f))
            continue
        a = pd.read_csv(
            r.path,
            usecols=[
                "cell_ID",
                "fov",
                "Area",
                "CenterX_local_px",
                "CenterY_local_px",
                "Mean.PanCK",
                "Mean.CD3",
                "Mean.CD45",
            ],
        )
        a["id"] = factor + "_" + a.cell_ID.astype(str) + "_" + a.fov.astype(str)
        a = a.merge(anno.reset_index(), on="id", validate="1:1")
        p = d[d.name.eq(tag + "_exprMat_file.csv.gz")].path.iloc[0]
        chunks = []
        for y in pd.read_csv(p, chunksize=4096, dtype="int32"):
            s = y.loc[y.cell_ID > 0, [k for k in y if k in genes + ["cell_ID", "fov"]]].copy()
            s["n"] = y.loc[
                y.cell_ID > 0,
                [k for k in y if k not in ["cell_ID", "fov"] and not k.startswith("NegPrb")],
            ].sum(axis=1)
            chunks.append(s)
        z = a.merge(pd.concat(chunks), on=["cell_ID", "fov"], validate="1:1")
        assert len(z) == len(a)
        z.to_pickle(f)
        print(f.name, len(z), z.fov.nunique(), z.n.min(), flush=True)
        matched += len(z)
    print("Matched", matched, len(anno))
    assert len(anno) == matched


if __name__ == "__main__":
    read()
