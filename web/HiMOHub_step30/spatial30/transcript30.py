from extract30 import *

p = "GEO/GSE314158"
q = d[d.projects.eq(p)]
obs = pd.read_csv(q[q.name.str.contains("_metadata")].path.iloc[0], low_memory=False)
obs["row"] = np.arange(len(obs))
cols = ["fov", "cell_ID"]
assert not obs.duplicated(cols).any()
codes = {}
out = sp.csr_matrix((len(obs), 9000), dtype="i4")
for chunk in pd.read_csv(
    q[q.name.str.contains("_tx_file")].path.iloc[0],
    chunksize=1000000,
    usecols=cols + ["target"],
    keep_default_na=False,
):
    v = chunk[chunk.cell_ID > 0].merge(obs[cols + ["row"]], on=cols, validate="many_to_one")
    units, z = np.unique(v.target.values.astype(str), return_inverse=True)
    local = np.array([codes.setdefault(g, len(codes)) for g in units], int)
    out += sp.csr_matrix((np.ones(len(v), "i4"), (v.row.values, local[z])), shape=out.shape)
    print(len(codes), out.nnz, flush=True)
g = np.array(list(codes))
keep = (
    ~np.char.startswith(g, "NegPrb")
    & ~np.char.startswith(g, "SystemControl")
    & ~np.char.startswith(g, "Negative")
    & ~np.char.startswith(g, "FalseCode")
)
print(g[~keep][:10])
X = out[:, np.flatnonzero(keep)]
save(
    "SKN-01",
    p,
    "CosMx",
    "Skin",
    "Psoriasis tissue array",
    X,
    g[keep],
    obs[["CenterX_local_px", "CenterY_local_px"]].values,
    "cells",
    block=obs.fov,
    minimum=(10, 5),
    source="Cell centroids",
    grid="knn",
    offset=obs[["CenterX_global_px", "CenterY_global_px"]].values,
)
