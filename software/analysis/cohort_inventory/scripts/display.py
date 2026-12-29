from common import *
import pandas as pd, anndata as ad, h5py


def store(h, key, x):
    if key in h and h[key].shape != x.shape:
        del h[key]
    if key in h:
        h[key][:] = x
    else:
        h.create_dataset(key, data=x)
    h[key].attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})


x = pd.read_csv("logs/coords.tsv", sep="\t").to_numpy(dtype="f")
with h5py.File("atlas/sample.h5ad", "r+") as a:
    assert x.shape == (len(a["obs/cell"]), 2)
    store(a["obsm"], "X_umap", x)
z = ad.read_h5ad("atlas/sample.h5ad", backed="r")
df = z.obs.copy()
df["U1"] = x[:, 0]
df["U2"] = x[:, 1]
df.to_csv("atlas/sample.tsv.gz", sep="\t")
z.file.close()
with h5py.File("matrix/atlas.h5ad", "r+") as a:
    k = a["obs"][a["obs"].attrs["_index"]].asstr()[:]
    for t, name in [
        ("atlas/aligned.tsv", "X_umap_aligned"),
        ("matrix/aligned.tsv.gz", "X_pca_aligned"),
    ]:
        frame = pd.read_csv(t, sep="\t", index_col=0)
        v = frame.reindex(k).to_numpy(dtype="f")
        assert np.isfinite(v[:, 0]).sum() == 9242
        store(a["obsm"], name, v)
v = ad.read_h5ad("matrix/atlas.h5ad", backed="r")
print(v.shape, len(df), list(v.obsm.keys()))
v.file.close()
