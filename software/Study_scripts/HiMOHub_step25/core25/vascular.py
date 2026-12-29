from core24.vascular import panels as original, diffs

panels = {
    **original,
    "T cells": ["CD3D", "CD3E", "CD3G", "TRAC", "CD247"],
    "B cells": ["MS4A1", "CD19", "CD79A", "CD79B", "CD22"],
    "Plasma": ["MZB1", "JCHAIN", "TNFRSF17", "IGKC"],
    "Myeloid": ["LST1", "TYROBP", "CSF1R", "FCER1G", "CD68"],
    "Cytotoxic": ["NKG7", "GZMA", "GZMB", "PRF1", "GNLY"],
    "Pan-immune": ["PTPRC", "CORO1A", "LCP1", "LAPTM5"],
    "Neutrophils": ["FCGR3B", "CSF3R", "CXCR2", "CEACAM8", "FPR1"],
    "Interferon": ["IFIT1", "IFI44L", "STAT1", "MX1", "ISG15"],
    "Rolling": ["SELE", "SELP"],
    "Arrest": ["ICAM1", "VCAM1"],
    "Lymphatics": ["LYVE1", "PROX1", "FLT4", "PDPN"],
    "Recruitment": ["CCL2", "CXCL9", "CXCL10", "CXCL11"],
    "Pericytes": ["RGS5", "PDGFRB", "CSPG4", "NOTCH3"],
    "Matrix": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"],
    "Collagen": ["COL1A1", "COL1A2", "COL3A1", "COL6A1"],
    "Leukocyte integrins": ["ITGAL", "ITGB2", "ITGA4", "ITGB1"],
}
immune = [
    "T cells",
    "B cells",
    "Plasma",
    "Myeloid",
    "Cytotoxic",
    "Pan-immune",
    "Neutrophils",
    "Interferon",
]
vess = [
    "Vascular vs adhesion",
    "Junctions",
    "Adhesion",
    "Endothelium",
    "Rolling",
    "Arrest",
    "CXCL9/10",
    "Adhesion vs EC",
    "Junctions vs EC",
    "Lymphatics",
    "Pericytes",
]
