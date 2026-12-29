from common import *
import anndata as ad, h5py

m = list(read("atlas/umap.tsv"))
um = {a["record"]: [float(a["U1"]), float(a["U2"])] for a in m}
with h5py.File("matrix/atlas.h5ad", "r+") as f:
    k = f["obs"][f["obs"].attrs["_index"]].asstr()[:]
    if "X_umap" in f["obsm"]:
        del f["obsm"]["X_umap"]
    x = f["obsm"].create_dataset(
        "X_umap", data=np.array([um.get(i, [np.nan, np.nan]) for i in k], "f")
    )
    x.attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})
x = ad.read_h5ad("matrix/atlas.h5ad", backed="r")
assert x.shape == (33316, 8572) and np.sum(np.isfinite(x.obsm["X_umap"][:, 0])) == len(m)
print(x.shape, len(m))
x.file.close()
