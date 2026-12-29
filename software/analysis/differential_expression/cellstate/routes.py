"""Predeclared state paths, restricted to a single project, sampling label and modality."""

A = {}


def route(key, title, roots, ends, mid, a, b, early, late):
    A[key] = {
        "name": title,
        "roots": roots.split(),
        "ends": ends.split(),
        "mid": mid.split(),
        "root": a,
        "end": b,
        "early": early.split(),
        "late": late.split(),
    }


route(
    "mnp",
    "Monocyte maturation",
    "MonoMac.01 MonoMac.08 MonoMac.11",
    "MonoMac.06",
    "MonoMac.07",
    "Classical monocytes",
    "Nonclassical monocytes",
    "S100A8 S100A9 VCAN FCN1 CD14",
    "FCGR3A MS4A7 CDKN1C LST1",
)
route(
    "cd8",
    "CD8 effector differentiation",
    "T.05",
    "T.07 T.10",
    "",
    "GZMK+ effector memory CD8 T cells",
    "FGFBP2+ cytotoxic CD8 T cells",
    "GZMK IL7R LTB CD27",
    "FGFBP2 PRF1 GNLY GZMH",
)
route(
    "b",
    "B cell memory axis",
    "B.01 B.04 B.06 B.10 B.13",
    "B.02 B.05 B.14",
    "B.03 B.16",
    "Naive-like B cells",
    "Memory-like B cells",
    "IGHD TCL1A FCER2 IL4R",
    "AIM2 CD27 TNFRSF13B CD82",
)
route(
    "nk",
    "NK cell maturation",
    "NK.08 NK.14",
    "NK.01 NK.04 NK.05 NK.06 NK.07 NK.09 NK.11 NK.12 NK.17 NK.18",
    "",
    "CD56-bright-like NK cells",
    "Cytotoxic NK cells",
    "XCL1 XCL2 NCAM1 SELL",
    "FCGR3A FGFBP2 GZMB PRF1",
)
route(
    "neut",
    "Neutrophil maturation",
    "Neutrophil.05 Neutrophil.06",
    "Neutrophil.01 Neutrophil.03 Neutrophil.04",
    "",
    "Immature neutrophils",
    "Mature neutrophils",
    "BPI MPO LTF MMP8",
    "FCGR3B CXCR2 FPR1 SELL",
)
route(
    "oligo",
    "Oligodendrocyte maturation",
    "OPC.01 OPC.02 OPC.03 OPC.04 OPC.05",
    "Oligodendrocyte.02 Oligodendrocyte.05",
    "Oligodendrocyte.04",
    "Oligodendrocyte precursors",
    "Myelin-rich oligodendrocytes",
    "PDGFRA VCAN CSPG4 OLIG1",
    "MOG MBP PLP1 MAG",
)
route(
    "ery",
    "Erythroid maturation",
    "Erythroid.01",
    "Erythroid.02",
    "",
    "TFRC+ erythroblasts",
    "Hemoglobin-rich erythroid cells",
    "TFRC MKI67 TOP2A",
    "HBA1 HBA2 HBB AHSP",
)
route(
    "fib",
    "Inflammatory fibroblast axis",
    "Fibroblast.01 Fibroblast.02 Fibroblast.06 Fibroblast.10 Fibroblast.22",
    "Fibroblast.03 Fibroblast.18 Fibroblast.21",
    "",
    "Adventitial-like fibroblasts",
    "Inflammatory fibroblasts",
    "PI16 DPT CFD APOD",
    "IL6 CXCL1 CXCL2 CXCL8",
)
route(
    "fibm",
    "Contractile fibroblast axis",
    "Fibroblast.01 Fibroblast.02 Fibroblast.06 Fibroblast.10 Fibroblast.22",
    "Fibroblast.16 Fibroblast.24",
    "",
    "Adventitial-like fibroblasts",
    "Myofibroblasts",
    "PI16 DPT CFD APOD",
    "ACTA2 TAGLN MYL9 TPM2",
)
route(
    "alveolar",
    "Alveolar epithelial axis",
    "Epithelial.04 Epithelial.17 Epithelial.23",
    "Epithelial.25",
    "",
    "Type 2 alveolar cells",
    "Type 1 alveolar cells",
    "SFTPC SFTPB ABCA3 SFTPA1",
    "AGER CAV1 AQP5 PDPN",
)
route(
    "astro",
    "Astrocyte reactivity",
    "Astrocyte.01",
    "Astrocyte.02 Astrocyte.04 Astrocyte.08",
    "",
    "Transporter-rich astrocytes",
    "Reactive-like astrocytes",
    "SLC1A3 SLC1A2 AQP4",
    "GFAP SERPINA3 VIM",
)
route(
    "micro",
    "Microglial antigen presentation",
    "Microglia.01 Microglia.02",
    "Microglia.05",
    "",
    "Homeostatic-like microglia",
    "MHC class II-rich microglia",
    "P2RY12 TMEM119 CX3CR1",
    "HLA-DPA1 HLA-DRA CD74",
)
route(
    "stellate",
    "Stellate cell matrix axis",
    "Stellate.01 Stellate.03 Stellate.12",
    "Stellate.04 Stellate.07 Stellate.09",
    "Stellate.05",
    "Retinoid-associated stellate cells",
    "Matrix-rich stellate cells",
    "LRAT RELN RBP1",
    "POSTN COL1A1 COL3A1",
)
