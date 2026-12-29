from cells import *


def post(k):
    if (units / k / "READY").exists() or not Path(str(loc(k)) + ".p").exists():
        return
    q = str(loc(k))
    genes = open(q + ".gene").read().splitlines()
    cb = open(q + ".bc").read().splitlines() if Path(q + ".bc").is_file() else None
    X = sp.csr_matrix(
        (np.fromfile(q + ".x", "i4"), np.fromfile(q + ".i", "i4"), np.fromfile(q + ".p", "i4")),
        shape=(len(np.fromfile(q + ".p", "i4")) - 1, len(genes)),
    )
    extra = {}
    if Path(q + ".md").is_file():
        meta = list(rows(q + ".md"))
        assert len(meta) == X.shape[0]
        for l in [
            "celltype",
            "cell_type",
            "CellType",
            "Celltype",
            "cell.type",
            "cell_type_final",
            "celltype_final",
            "Cell_Type",
            "Cell_Type_Fine",
        ]:
            if l in meta[0]:
                extra["label"] = [a[l] for a in meta]
                break
        if project(k) == "GEO/GSE305477":
            assert all(
                m["Filtering"] == "Keep" and m["Doublet.Classification"] == "Singlet" for m in meta
            )
    emit(k, X, genes, cb, extras=extra)


for k in files:
    if files[k]["name"].startswith(
        (
            "GSE305477_snRNA",
            "GSE324954_rawcount_scrna",
            "GSE299518_All",
            "GSE202379_Seurat",
            "GSE307512_Combination",
            "pdd_copd_public",
        )
    ):
        try:
            post(k)
        except Exception as e:
            print("FAIL", k, files[k]["name"], str(e)[:120])
