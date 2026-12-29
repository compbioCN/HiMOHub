from common import *
import pandas as pd, anndata as ad, scipy.sparse as sp
from concurrent.futures import ProcessPoolExecutor

genes = [r["gene"] for r in read("cells/panel.tsv")]
cache = Path(os.environ.get("H7_TMP", here / ".h7-staging"))


def library(job):
    folder, clf, r = job
    ids = r["file_id"]
    rng = np.random.default_rng(seed(ids))
    t = Path(folder) / r["path"]
    v = np.load(t)
    f = Path(clf) / ids[:2] / (ids + ".npz")
    codes = ["Unassigned"] + np.load("classify/model.npz")["labels"].tolist()
    label = np.load(f)["code"]
    p = np.load(Path(clf) / "states" / ids[:2] / (ids + ".npz"))["state_id"]
    ix = np.sort(rng.choice(len(p), min(30, len(p)), replace=False))
    y = sp.load_npz(t).tocsr()[ix]
    df = pd.DataFrame(
        dict(
            source=folder,
            file_id=ids,
            project=r["project"],
            job="",
            disease_id=r["registered_diseases"],
            source_index=v["source_column"][ix],
            donor="",
            arm="unlinked",
            umi=v["total_umi"][ix],
            lineage=np.array(codes)[label[ix]],
            state_id=p[ix],
            annotation="projected",
        )
    )
    return y, df, v["mapped"].astype(bool)


def cells(r):
    j = r["contrast"]
    ids = r["file_id"]
    rng = np.random.default_rng(seed(j))
    a = ad.read_h5ad(r["file"], backed="r")
    o = a.obs
    sel = np.flatnonzero(o.eligible_donor & o.exclusive_row)
    _, who, count = np.unique(o.donor.iloc[sel], return_inverse=True, return_counts=True)
    ix = np.sort(rng.choice(sel, min(1400, len(sel)), replace=False, p=1 / count[who] / len(count)))
    v = np.load(cache / (j + ".npz"))
    y = sp.csr_matrix(
        (v["data"], v["indices"].astype("i4"), v["indptr"]), shape=(len(o), len(genes))
    )[ix]
    h = o.iloc[ix]
    assert (h.index.to_numpy().astype(int) == v["meta"][ix, 0]).all()
    df = pd.DataFrame(
        dict(
            source="cells",
            file_id=ids,
            project=r["project"],
            job=j,
            disease_id=r["disease_id"],
            source_index=h.index.to_numpy().astype("i8"),
            donor=h.donor.to_numpy(),
            arm=h.arm.to_numpy(),
            umi=h.umi.to_numpy(),
            lineage=h.lineage.to_numpy(),
            state_id=h.state_id.to_numpy(),
            annotation="source",
        )
    )
    mask = a.var.measured.to_numpy()
    a.file.close()
    return y, df, mask


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as e:
        results = list(e.map(cells, read("cells/shards.tsv")))
        for folder, clf in [
            ("expanded_cells", "classify"),
            ("additional_cells", "additional_labels"),
        ]:
            if Path(folder + "/index.tsv").is_file() and Path(clf + "/labels.tsv").exists():
                results.extend(
                    e.map(
                        library,
                        [(folder, clf, r) for r in read(folder + "/index.tsv")],
                        chunksize=6,
                    )
                )
    out = pd.concat([v[1] for v in results], ignore_index=True)
    out.index = out.file_id + "_" + out.source_index.astype(str)
    out.index.name = "cell"
    assert out.index.is_unique
    mask = {v[1].file_id.iloc[0]: v[2] for v in results if len(v[1])}
    X = sp.vstack([v[0] for v in results], format="csr").astype("i4")
    z = ad.AnnData(X, obs=out, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    z.uns["measured"] = pd.DataFrame.from_dict(mask, orient="index", columns=genes)
    z.uns["method"] = (
        "Balanced display sample. Original RNA counts on 1509 selected genes. Each library contributes up to 30 cells. Source studies contribute up to 1400 donor-balanced cells per contrast after physical deduplication. Use raw shards for inference."
    )
    z.var["map_gene"] = z.uns["measured"].mean(0).to_numpy() >= 0.95
    keep = z.var.map_gene.to_numpy()
    Y = np.log1p((X[:, keep].toarray().astype("f") * 1.0e4) / out.umi.to_numpy(dtype="f")[:, None])
    # No group, lineage or project labels enter PCA. Zero-impute missing entries at gene mean after centering.
    Y -= Y.mean(0)
    Y /= Y.std(0) + 0.15
    np.clip(Y, -6.0, 6.0, out=Y)
    for t, idx in out.groupby("file_id", observed=True).indices.items():
        Y[np.ix_(idx, np.flatnonzero(~mask[t][keep]))] = 0
    val, basis = np.linalg.eigh(Y.T @ Y)
    Z = Y @ basis[:, -40:]
    z.obsm["X_pca"] = Z
    pd.DataFrame(Z).to_csv("logs/joint.tsv", sep="\t", index=False)
    z.write_h5ad("atlas/sample.h5ad", compression="lzf")
    print(z.shape, len(mask), sum(keep), flush=True)
