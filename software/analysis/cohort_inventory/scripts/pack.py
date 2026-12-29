from common import *
import anndata as ad, pandas as pd
from meta import origin
import scipy.sparse as sp

tab = pd.read_csv("matrix/profiles.tsv.gz", sep="\t", dtype=str, keep_default_na=False).set_index(
    "record"
)
tab["block"] = tab.contrast.map(origin)
tab["usage"] = np.where(
    tab.layer == "fine",
    "author_subtype",
    np.where(
        tab.layer == "combat",
        "ambiguous",
        np.where(
            (tab.layer == "extra") & (tab.contrast == "ENDO_snRNAseq_uterus"),
            "pre_repair",
            np.where(
                tab.layer.str.endswith("D") | (tab.contrast == "Pulp"), "descriptive", "model"
            ),
        ),
    ),
)
tab["ref"] = tab.contrast.map(
    {x["contrast"]: x["reference_class"] for x in read(S / "reference/sc_studies.tsv")}
).fillna("source_defined")
for k in ["cells", "umi", "kept", "passed", "row"]:
    tab[k] = tab[k].astype("i4")
progs = list(read("atlas/programs.tsv"))
g = [a["gene"] for a in read("matrix/background.tsv")]
pop = []
scores = []
mapped = []
for key, tb in tab.groupby("dataset", sort=False):
    assert list(tb.row) == list(range(len(tb)))
    X = np.load("matrix/" + key + ".npz")["X"]
    s = np.load("matrix/" + key + ".mp.npz")
    pop.append(X)
    scores.append(s["score"])
    mapped.append(s["mapped"])
a = np.vstack(pop)
del pop
assert np.all(a.sum(1) <= tab.umi.to_numpy())
mod = [z["program"] for z in progs]
b = ad.AnnData(a, obs=tab, var=pd.DataFrame(index=g))
b.obsm["programs"] = pd.DataFrame(np.vstack(scores), columns=mod, index=tab.index)
b.uns["mapping"] = pd.DataFrame(np.vstack(mapped), columns=mod, index=tab.dataset.unique())
b.uns["description"] = (
    "Counts in 8572 common symbols. One row per donor/specimen and cell class. Use passed, usage, block and layer. Do not add overlapping contrasts or fine and parent rows. Program score coverage by source in uns.mapping."
)
b.uns["top_genes"] = pd.DataFrame(progs).set_index("program")[["top30", "lineage"]]
# Same observation order for all matrices. PCA uses within-library log abundance. Selection label-free.
use = (tab.passed == 1) & (tab.usage == "model") & (tab.level == "broad")
keepers = ~tab[["project", "donor", "lineage"]].duplicated()
fit = use & keepers
L = np.log1p(a.astype("f") * (1.0e4 / tab.umi.to_numpy(dtype="f")[:, None]))
D = L[fit]
sd = D.std(0)
rank = np.zeros(len(sd))
for h in np.array_split(D.mean(0).argsort(), 20):
    rank[h] = sd[h] / max(np.median(sd[h]), 0.05)
sel = np.argsort(-rank)[:1600]
Q = (L[:, sel] - D[:, sel].mean(0)) / (sd[sel] + 0.1)
Q = np.clip(Q, -5, 5)
T = Q[fit]
V = np.random.default_rng(912).normal(size=(Q.shape[1], 65)).astype("f")
for i in range(5):
    V = np.linalg.qr(T.T @ (T @ V))[0]
_, _, basis = np.linalg.svd(T @ V, full_matrices=False)
coord = Q @ V @ basis[:40].T
b.obsm["X_pca"] = coord
b.obs["pca_training"] = fit.to_numpy()
b.var["hvg"] = np.isin(np.arange(len(g)), sel)
pd.DataFrame(coord[fit], index=tab.index[fit]).to_csv("matrix/pca.tsv.gz", sep="\t")
b.write_h5ad("matrix/atlas.h5ad", compression="lzf")
print("profiles", b.shape, "PCA plotted", fit.sum(), flush=True)
