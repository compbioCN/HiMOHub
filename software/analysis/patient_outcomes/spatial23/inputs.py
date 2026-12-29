"""Independent spatial series. Read original RNA counts and confirm previous section alignment."""

from pathlib import Path
import pandas as pd, numpy as np, scipy.sparse as sp
import sys

W = Path(__file__).resolve().parent
R = W.parents[1]
X = R / "regulatory_evidence/spatial"
K = R / "program_discovery/spatial_reg/data"
Q = W / "private"
O = W / "public"
programs = {
    "IgG": "IGHG1 IGHG2 IGHG3 IGHG4",
    "IgA": "IGHA1 IGHA2",
    "C1Q": "C1QA C1QB C1QC",
    "Residency": "ITGAE CD69 CXCR6 ZNF683 ITGA1",
    "Fib. inflammation": "IL6 CXCL1 CCL2 IL11 MMP3 CXCL8",
    "Plasma": "MZB1 XBP1 JCHAIN TNFRSF17",
    "B cell": "MS4A1 CD19 BANK1",
    "Myeloid": "LST1 CSF1R TYROBP AIF1 FCER1G",
    "T cell": "TRAC CD3D CD3E CD2",
    "Fibroblast": "DCN COL1A2 PDGFRA",
    "Epithelial": "EPCAM KRT8 KRT19 KRT14 KRT5",
    "Endothelial": "VWF CDH5 PECAM1",
    "Macrophage": "CD163 MRC1 MSR1 CD68",
    "Chemokine": "CXCL9 CXCL10",
    "Homing": "CCL19 CCL21 CXCL12",
}
programs = {k: s.split() for k, s in programs.items()}
genes = sum(programs.values(), [])
assert len(genes) == len(set(genes))


def write(z, k):
    z.to_csv(O / f"Space23_{k}.tsv", sep="\t", index=False, float_format="%.10g")


if __name__ == "__main__":
    sys.path.insert(0, str(X))
    import extract as V

    if "grid" in sys.argv:
        V.M = Q
        V.genes = genes
        for s in ["202011", "347797"]:
            V.ten(s)
        V.skin()
        for f in Q.glob("*.npz"):
            x = X / "intermediate" / f.name
            if not x.exists():
                continue
            a, b = dict(np.load(f)), dict(np.load(x))
            for col in ["src", "study", "group", "donor", "row", "col", "umi", "det"]:
                np.testing.assert_array_equal(a[col], b[col])
            for g in set(genes) & set(b["genes"]):
                np.testing.assert_array_equal(
                    a["counts"][:, genes.index(g)], b["counts"][:, list(b["genes"]).index(g)]
                )
    if "seg" in sys.argv:
        d = V.d
        for r in d[
            d.projects.eq("GEO/GSE234713") & d.name.str.contains("exprMat_file")
        ].itertuples():
            fac = r.name.split("_exprMat")[0].split("_", 1)[1]
            p = Q / ("cos_" + fac + ".pkl")
            if p.exists():
                continue
            a = pd.read_pickle(X / "cosmx" / (fac + ".pkl"))
            y = pd.read_csv(
                r.path, usecols=lambda c: c in genes + ["fov", "cell_ID"], dtype="int32"
            )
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
        h.to_pickle(Q / "xen.pkl")
        print(h.shape)
