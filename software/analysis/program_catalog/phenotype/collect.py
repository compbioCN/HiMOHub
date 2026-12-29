"""Extract signed-off program discovery donor pseudobulk and external expression series."""

from pathlib import Path
import os, sys
import numpy as np, pandas as pd

home = Path(__file__).resolve().parent
root = home.parents[1]
atlas = root / "program_families/atlas"
src = root / "program_discovery/discovery"
sys.path.insert(0, str(src))
import common as ss

os.chdir(src)
tab = ss.data()
x = tab[tab.p.str.contains("_blood") | tab.p.eq("0e5c75_ileum")].copy()
fam = pd.read_table(home.parent / "atlas13/names.tsv")
gs = {r.signature: r.genes.split("|") for r in fam.itertuples()}
syms = sorted(set.union(*[set(t) for t in gs.values()]))
out = []
metadata = []
for p, t in x.groupby("p"):
    C, H = ss.mat(p)
    z = t[
        t.cluster.isin(
            [
                "Total",
                "MonoMac",
                "T",
                "B",
                "NK",
                "DC",
                "Epithelial",
                "Plasma",
                "Neutrophil",
                "Platelet",
            ]
        )
    ].copy()
    h = C[z.id]
    assert (h.sum(1).A1 == z.depth).all()
    gi = pd.Index(H).get_indexer(syms)
    good = gi >= 0
    arr = np.full((len(z), len(syms)), np.nan)
    arr[:, good] = np.log2(1 + 1e6 * h[:, gi[good]].toarray() / z.depth.values[:, None])
    z = z[
        [
            "sid",
            "p",
            "cluster",
            "lineage",
            "dn",
            "n",
            "depth",
            "dx",
            "tissue",
            "inflammation",
            "modality",
            "age_num",
            "sex",
            "batch",
            "project",
            "donor",
            "block",
            "disease",
        ]
    ]
    z["project_gene_n"] = len(H)
    out.append(pd.DataFrame(arr, columns=syms))
    metadata.append(z)
a = pd.concat(out, ignore_index=True)
m = pd.concat(metadata, ignore_index=True)
assert not m.duplicated(["p", "sid", "cluster"]).any()
m.to_csv(home / "cell_meta.tsv", sep="\t", index=False)
np.savez_compressed(home / "cell_scores.npz", arr=a.to_numpy(dtype="f"), genes=np.array(syms))
print(m.groupby(["p", "cluster"]).size().unstack().to_string(), flush=True)
# Contrast files may share the same people. Keep one data series per source group.
bulk = root / "program_discovery/evaluation"
sys.path.insert(0, str(bulk))
import modules as b

T = b.rows.copy()
T = T[
    T.compartment.isin(["Blood", "PBMC"])
    & T.design.eq("case_ref")
    & (T.n1.astype(int) >= 20)
    & (T.n0.astype(int) >= 5)
].copy()
T["input_n"] = T.n1.astype(int)
T = T.sort_values(["input_n", "idx"], ascending=[False, True]).drop_duplicates("block")
metadata = []
out = []
for r in T.itertuples():
    g, u, V, D, *_ = b.load(r.idx)
    v = pd.DataFrame(V, columns=g).reindex(columns=syms)
    fill = np.isfinite(v.to_numpy()).all(0)
    case = D[:, 1].astype(bool)
    A = D[case]
    A = np.delete(A, 1, axis=1)
    use = np.linalg.matrix_rank(A)
    assert int(case.sum()) == r.input_n
    if case.sum() - use < 12:
        continue
    # residualize prior study design among cases only
    X = v.values[case][:, fill]
    X -= A @ np.linalg.lstsq(A, X, rcond=None)[0]
    X /= np.maximum(X.std(0, ddof=1), 1e-8)
    W = np.full((len(X), len(syms)), np.nan, dtype="f")
    W[:, fill] = X
    meta = pd.DataFrame(
        {
            k: getattr(r, k)
            for k in [
                "project",
                "idx",
                "disease_id",
                "block",
                "compartment",
                "assay",
                "unit",
                "covariates",
            ]
        },
        index=np.arange(len(W)),
    )
    meta["df"] = len(W) - use
    out.append(W)
    metadata.append(meta)
m = pd.concat(metadata, ignore_index=True)
m.to_csv(home / "bulk_meta.tsv", sep="\t", index=False)
np.savez_compressed(home / "bulk_scores.npz", arr=np.vstack(out), genes=np.array(syms))
print(len(m), m.block.nunique(), m.disease_id.nunique(), flush=True)
