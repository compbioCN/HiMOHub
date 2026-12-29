"""Source-level identity enrichments among named lineages."""

from helpers import *
import sys, multiprocessing as mp
import scipy.sparse as sp

sys.path.insert(0, str(here10))
from open_counts import index

rows, s, g, units, coverage = index("lineage")
f = read("families.tsv")
markers = {
    "T": "CD3D CD3E TRAC CD2 CD247 CD8A CD4 TCF7 LTB CD7 IL7R THEMIS",
    "MonoMac": "CSF1R CD68 C1QA C1QC TYROBP CD14 CD163 FCGR3A LYZ MS4A7 CD86 FGL2",
    "Endothelial": "PECAM1 CDH5 VWF KDR EMCN PLVAP ESAM EGFL7 CLDN5 RAMP2 FLT1 ADGRL4",
    "Fibroblast": "COL1A1 COL1A2 LUM DCN COL3A1 PDGFRA COL6A3 FBLN1 COL6A2 PI16 FAP DPT",
    "Mural": "ACTA2 TAGLN MYH11 RGS5 PDGFRB NOTCH3 MCAM CSPG4 CNN1 DES PLN MYL9",
}
mi = sum([x.split() for x in markers.values()], [])
ms = {k: np.array([mi.index(i) for i in v.split()]) for k, v in markers.items()}
keys = list(markers)
idx = pd.Index(g).get_indexer(mi)
assert min(idx) >= 0


def compute(key):
    r = rows[rows.unit == key].copy()
    if not r.lineage.isin(keys).any():
        return
    mask = coverage.getrow(units.index[units.unit == key][0]).toarray().ravel().astype(bool)
    X = (
        sp.load_npz(here10 / "foundation/by_class" / (key + ".npz"))[r.unit_row.to_numpy()][:, idx]
        .toarray()
        .astype(float)
    )
    assert X.shape == (len(r), len(mi))
    X[:, ~mask[idx]] = np.nan
    own = r.mapped.values
    genes = pd.DataFrame(X).groupby(r.uid.values).transform("sum").values
    rest = r.groupby("uid").mapped.transform("sum").to_numpy() - own
    use = (
        (own >= 10000)
        & (r.n >= 20)
        & (rest >= 10000)
        & (r.lineage.isin(keys))
        & ((r.groupby("uid").n.transform("sum").to_numpy() - r.n) >= 20)
    )
    if not use.any():
        return
    L = np.log2(1 + 1e6 * X[use] / own[use, None]) - np.log2(
        1 + 1e6 * (genes - X)[use] / rest[use, None]
    )
    return pd.concat(
        [r.loc[use, ["uid", "lineage"]].reset_index(drop=True), pd.DataFrame(L, columns=mi)], axis=1
    )


if __name__ == "__main__":
    with mp.get_context("fork").Pool(5) as pool:
        z = pd.concat(
            [out for out in pool.imap(compute, rows.unit.unique()) if out is not None],
            ignore_index=True,
        )
    z = z.merge(s[["donor", "tissue", "block", "modality"]], on="uid")
    print(z.shape)
    y = z.groupby(["modality", "lineage", "block", "donor"])[mi].median().reset_index()
    w = y.groupby(["modality", "lineage", "block"])[mi].median().reset_index()
    put(w, "marker_source")
    for k, v in markers.items():
        y["score_" + k] = y[v.split()].median(axis=1)
    put(y.drop(columns=mi), "modules")
    tmp = []
    for (mode, line), b in w.groupby(["modality", "lineage"]):
        for G in mi:
            x = b[G].dropna()
            if len(x) < 5:
                continue
            pv = st.wilcoxon(x, alternative="greater").pvalue if x.abs().max() > 0 else 1
            tmp.append(
                [
                    mode,
                    line,
                    G,
                    next(k for k, v in markers.items() if G in v.split()),
                    len(x),
                    x.median(),
                    pv,
                ]
            )
    t = pd.DataFrame(tmp, columns="modality lineage gene expected groups effect pval".split())
    v = t[t.modality == "cell"].merge(
        t[t.modality == "nucleus"],
        on=["lineage", "gene", "expected"],
        suffixes=["_cell", "_nucleus"],
    )
    v["pmax"] = v[["pval_cell", "pval_nucleus"]].max(axis=1)
    v["q"] = bh(v.pmax)
    put(v, "identity")
    print(v.query("q<.05 and lineage==expected").groupby("lineage").gene.apply(list))
    z = z[z.tissue.isin(z.groupby("tissue").filter(lambda a: a.modality.nunique() == 2).tissue)]
    for k, v in markers.items():
        z.loc[z.lineage == k, "score"] = z.loc[z.lineage == k, v.split()].median(axis=1)
    u = (
        z.groupby(["modality", "lineage", "tissue", "block", "donor"])
        .score.median()
        .reset_index()
        .groupby(["modality", "lineage", "tissue", "block"])
        .score.median()
        .reset_index()
    )
    put(u, "same_tissue")
    print(u.groupby(["lineage", "tissue", "modality"]).score.median().unstack().dropna())
