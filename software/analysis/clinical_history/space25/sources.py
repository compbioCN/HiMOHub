"""Aligned spatial assays for S67. Check new gene subsets against older extractions."""

from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
import sys

D = Path(__file__).resolve().parent
W = D.parent
R = W.parent
Q = D / "private"
O = D / "public"
Grid = Q / "grids"
Grid.mkdir(exist_ok=True)
V = R / "regulatory_evidence/spatial"
K = R / "program_discovery/spatial_reg/data"
G = {
    "Adhesion": "ICAM1 VCAM1",
    "Chemokine": "CXCL9 CXCL10",
    "CCL2": "CCL2",
    "CXCL12": "CXCL12",
    "ICAM1": "ICAM1",
    "VCAM1": "VCAM1",
    "Angiogenesis": "KDR FLT1 ANGPT2",
    "T cells": "CD3D CD3E CD2 TRAC",
    "B cells": "MS4A1 CD19 CD79A",
    "Myeloid": "TYROBP LST1 FCER1G AIF1 CSF1R",
    "Plasma": "MZB1 JCHAIN TNFRSF17",
    "Endothelium": "PECAM1 CDH5 VWF CLDN5",
    "Fibroblasts": "PDGFRA DCN COL1A1 COL1A2",
    "Epithelial": "KRT8 KRT18 KRT14 KRT5 EPCAM KRT19",
    "C1Q": "C1QA C1QB C1QC",
    "Effector": "CCL5 GZMA GZMB PRF1 GNLY",
    "Residency": "ITGA1 ITGAE CD69 CXCR6 ZNF683",
    "S100": "S100A8 S100A9 S100A12 IL1B VCAN",
    "IgG": "IGHG1 IGHG2 IGHG3 IGHG4",
    "IgA": "IGHA1 IGHA2",
    "Integrin": "ITGAL ITGB2",
    "IFNG": "IFNG",
    "CXCR3": "CXCR3",
    "CCR2": "CCR2",
    "Other": "ACKR1 MADCAM1 ICAM2 SELE SELP HLA-DRA CD74 LYVE1 PROX1 PDPN COL15A1",
}
G = {k: v.split() for k, v in G.items()}
genes = sorted({x for t in G.values() for x in t})


def save(z, name, by=None):
    x = pd.DataFrame(z)
    if by is not None:
        valid = x.p.notna()
        if by:
            x.loc[valid, "q"] = x[valid].groupby(by).p.transform(stats.false_discovery_control)
        else:
            x.loc[valid, "q"] = stats.false_discovery_control(x.loc[valid, "p"])
    x.to_csv(O / f"Space25_{name}.tsv", sep="\t", index=False, float_format="%.10g")
    return x


def read(k):
    return pd.read_table(O / f"Space25_{k}.tsv")


def test(x):
    x = np.asarray(x, dtype=float)
    h = stats.ttest_1samp(x, 0)
    return [len(x), int((x > 0).sum()), x.mean(), *h.confidence_interval(), h.pvalue]


def segmented():
    d = pd.read_pickle(W / "regions/private/manifest.pkl")
    for r in d[d.projects.eq("GEO/GSE234713") & d.name.str.contains("exprMat_file")].itertuples():
        fac = r.name.split("_exprMat")[0].split("_", 1)[1]
        p = Q / ("cos_" + fac + ".pkl")
        a = pd.read_pickle(V / "cosmx" / (fac + ".pkl"))
        y = pd.read_csv(r.path, usecols=lambda c: c in genes + ["fov", "cell_ID"], dtype="int32")
        t = a[["fov", "cell_ID"]].merge(y[y.cell_ID > 0], validate="1:1", on=["fov", "cell_ID"])
        assert len(t) == len(a)
        for key in set(genes) & set(a):
            assert np.array_equal(t[key], a[key])
        print(fac, len(t), flush=True)
        t.to_pickle(p)
    feat = pd.read_table(K / "renal_features.tsv")
    x = sp.load_npz(K / "renal_matrix.npz")
    gs = [g for g in genes if g in set(feat.gene)]
    h = pd.DataFrame(x[:, [feat.gene.tolist().index(g) for g in gs]].toarray(), columns=gs)
    a = pd.read_pickle(K / "renal_cells.pkl.gz")
    for key in set(gs) & set(a):
        assert np.array_equal(h[key], a[key])
    h.to_pickle(Q / "xen.pkl")
    print(h.shape)


def grid():
    sys.path.insert(0, str(V))
    import extract as v

    v.M = Grid
    v.genes = genes
    for k in ["347797", "202011", "318039", "277435"]:
        v.ten(k)
    v.skin()
    v.gland()
    for p in Grid.glob("*.npz"):
        t = V / "intermediate" / p.name
        if not t.exists():
            continue
        a, b = dict(np.load(p)), dict(np.load(t))
        for k in ["umi", "row", "col", "src", "study", "donor", "group", "det"]:
            np.testing.assert_array_equal(a[k], b[k])
        for g in set(a["genes"]) & set(b["genes"]):
            np.testing.assert_equal(
                a["counts"][:, genes.index(g)], b["counts"][:, list(b["genes"]).index(g)]
            )


if __name__ == "__main__":
    if "seg" in sys.argv:
        segmented()
    if "grid" in sys.argv:
        grid()
