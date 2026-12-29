"""Optional developer check on balanced, unprojected landmark clusters."""

from ontology import HERE
import pandas as pd, numpy as np, scipy.sparse as sp
from pathlib import Path


def check():
    root = HERE.parent
    path = root / "models"
    check = HERE / "check" / "training"
    check.mkdir(exist_ok=True, parents=True)
    df = pd.read_pickle(path / "assigned.pkl")
    print("Loaded", len(df), flush=True)
    df["cluster"] = ""
    for directory in sorted(path.glob("*/partition.tsv")):
        p = directory.parent
        partition = pd.read_csv(directory, sep="\t")
        j = np.load(p / "model.npz")["j"]
        assert len(partition) == len(j)
        df.iloc[j, df.columns.get_loc("lineage")] = p.name
        df.iloc[j, df.columns.get_loc("cluster")] = np.array(
            [f"{p.name}.{k:03d}" for k in partition.cluster]
        )
    df.loc[df["mode"] == "unknown", "mode"] = "cell"
    use = (df.cluster != "").to_numpy()
    y = df[use]
    ids, keys = pd.factorize(y.cluster, sort=True)
    n = np.bincount(ids)
    ncols = len(keys)
    C = sp.csr_matrix((np.ones(use.sum(), "f"), (ids, np.flatnonzero(use))), shape=(ncols, len(df)))
    group = (
        y.groupby(["cluster", "lineage", "label", "tissue", "mode", "project"], dropna=False)
        .size()
        .reset_index(name="cells")
    )
    group.to_csv(check / "original.tsv.gz", sep="\t", index=False)
    genes = pd.read_csv(root / "core/genes.tsv", sep="\t", keep_default_na=False).gene.to_numpy(str)
    print("Groups", ncols, "genes", len(genes), flush=True)
    x = sp.load_npz(path / "fit.npz")
    print("Landmarks", x.shape, flush=True)
    assert x.shape == (len(df), len(genes))
    m = (C @ x).toarray() / n[:, None]
    x.eliminate_zeros()
    x.data[:] = 1
    d = (C @ x).toarray() / n[:, None]
    np.savez(
        check / "expression.npz",
        symbols=genes,
        cluster=keys.to_numpy(str),
        lineage=np.array([k.split(".")[0] for k in keys]),
        mean=m.astype("f"),
        detected=d.astype("f"),
    )
    print("Ready", flush=True)


if __name__ == "__main__":
    check()
