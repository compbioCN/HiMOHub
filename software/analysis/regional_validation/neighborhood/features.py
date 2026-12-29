from pathlib import Path
import pandas as pd, numpy as np, scipy.sparse as sp

D = Path(__file__).resolve().parent
I = D / "local"
U = D / "public"
I.mkdir(exist_ok=True)
U.mkdir(exist_ok=True)
R = D.parents[1]
V = R / "regulatory_evidence/spatial"
K = R / "program_discovery/spatial_reg/data"
P = dict(
    S100="CD14 LYZ S100A9 VCAN",
    C1Q="C1QB C1QC MRC1 CD163",
    CXCL="CXCL9 CXCL10",
    Early="CXCL1 CXCL2 CXCL3 CXCL8 IL6 PTGS2",
    IFN="STAT1 OAS3 ICAM1 CIITA CD74",
    ECM="COL1A1 COL3A1 FN1 LUM COL6A3",
    Cytotoxic="GZMA GZMB GZMH PRF1 GNLY CCL5",
    Tsignal="IFNG CXCR3 CD8A GZMK",
    Inflammatory="IL1B TNF CCL3 CCL4",
    Homing="CCL19 CCL21 CXCL12",
    Remodel="MMP1 MMP3 MMP9 MMP14 TIMP1",
    Contract="ACTA2 TAGLN",
    Cycle="MKI67 TOP2A STMN1",
)
genes = sum([v.split() for v in P.values()], [])
assert len(genes) == len(set(genes))


def save(t, k):
    t.to_csv(U / (k + ".tsv"), sep="\t", index=False, float_format="%.9g")


if __name__ == "__main__":
    d = pd.read_table(R / "source_registry/tables/manifest.tsv")
    for r in d[d.projects.eq("GEO/GSE234713") & d.name.str.contains("exprMat_file")].itertuples():
        fac = r.name.split("_exprMat")[0].split("_", 1)[1]
        f = I / ("count" + fac + ".npy")
        if f.exists():
            continue
        a = pd.read_pickle(V / "cosmx" / (fac + ".pkl"))
        y = pd.read_csv(r.path, usecols=genes + ["fov", "cell_ID"], dtype="int32")
        t = a[["fov", "cell_ID"]].merge(y[y.cell_ID > 0], validate="1:1", on=["fov", "cell_ID"])
        for key in set(genes) & set(a):
            assert np.array_equal(t[key], a[key])
        print(fac, len(t), flush=True)
        np.save(f, t[genes].to_numpy())
    feat = pd.read_table(K / "renal_features.tsv")
    X = sp.load_npz(K / "renal_matrix.npz")
    X = X[:, [feat.gene.tolist().index(g) for g in genes]].toarray()
    np.save(I / "renal.npy", X)
    save(
        pd.DataFrame([[k, x] for k, z in P.items() for x in z.split()], columns=["module", "gene"]),
        "Spatial_genes",
    )
    print(X.shape)
