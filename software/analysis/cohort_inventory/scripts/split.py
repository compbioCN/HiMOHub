from live import *
import pandas as pd, anndata as ad
from meta import origin


def split(j):
    f = cache / (j + ".npz")
    k, _, d, z, rec = targets[j]
    name = pref(k, j)
    if not f.is_file():
        return
    info = list(read(d / "cell_types.tsv"))
    q = {a["donor"]: a for a in read(d / "qc.tsv")}
    obj = np.load(f)
    data = obj["meta"]
    ix = data[:, 1]
    raw = sp.csr_matrix(
        (obj["data"], obj["indices"].astype("i4"), obj["indptr"]), shape=(len(ix), len(panel))
    )
    assert np.array_equal(np.diff(raw.indptr), np.diff(obj["indptr"]))
    var = pd.DataFrame(index=pd.Index(panel, name="symbol"))
    var["measured"] = np.isin(np.arange(len(panel)), obj["mapped"])
    mat = pd.DataFrame(index=pd.Index(data[:, 0].astype(str), name="source_row"))
    for key in ["donor", "arm", "lineage", "cell_type"]:
        mat[key] = pd.Categorical(np.asarray([r[key] for r in info], object)[ix])
    mat["eligible_donor"] = np.asarray([int(q[a["donor"]]["kept"]) >= 100 for a in info])[ix]
    mat["umi"] = data[:, 2]
    mat["detected"] = data[:, 3]
    mat["mt_umi"] = data[:, 4]
    mat["label_index"] = ix
    mat["exclusive_row"] = np.ones(len(ix), bool)
    if j in ["AD_paired", "CD_activity", "Park_cortex", "UC_sigmoid"]:
        sib = {
            "AD_paired": "AD_skin",
            "CD_activity": "CD_ibdverse",
            "Park_cortex": "ADem_cortex",
            "UC_sigmoid": "CD_sigmoid",
        }[j]
        assert targets[sib][-1]["file_id"] == rec["file_id"]
        src = cache / (sib + ".npz")
        if not src.is_file():
            return
        mat["exclusive_row"] = ~np.isin(data[:, 0], np.load(src)["meta"][:, 0])
    usable = mat.eligible_donor.to_numpy() & mat.exclusive_row.to_numpy()
    classes = mat.lineage.cat.categories.tolist()
    for cls in classes:
        sl = np.flatnonzero((mat.lineage == cls).to_numpy())
        x = raw[sl]
        detail = data[sl]
        np.savez(
            cache / f"{cls}.{j}.sub",
            meta=detail,
            idx=sl,
            unique=usable[sl],
            indices=x.indices.astype("u2"),
            indptr=x.indptr,
            data=x.data,
        )
    adata = ad.AnnData(raw, obs=mat, var=var)
    adata.uns.update(
        dict(
            contrast=j,
            project=z["source"],
            disease_id=z["disease_id"],
            selection=z["selection"],
            mode=z["suspension"],
            file_id=rec["file_id"],
            matrix="Raw counts for panel genes only. source_row is the zero-based source H5AD index. Use measured and exclusive_row.",
        )
    )
    adata.write_h5ad("cells/" + j + ".h5ad", compression="lzf")
    print("SAVE", j, len(ix), flush=True)
    save(
        "cells/index_" + j + ".tsv",
        [
            dict(
                dataset=name,
                contrast=j,
                project=z["source"],
                disease_id=z["disease_id"],
                file_id=rec["file_id"],
                mode=z["suspension"],
                profiles=len(ix),
                non_reused=mat.exclusive_row.sum(),
                usable=usable.sum(),
                measured=len(obj["mapped"]),
                classes=len(classes),
            )
        ],
    )


def work(j):
    try:
        split(j)
    except Exception as e:
        import traceback

        traceback.print_exc()


if __name__ == "__main__":
    with ProcessPoolExecutor(5) as pool:
        jobs = [
            j
            for j in targets
            if j in sys.argv[1:] or not Path("cells/index_" + j + ".tsv").is_file()
        ]
        list(pool.map(work, jobs))
