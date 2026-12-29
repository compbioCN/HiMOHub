from core25.vascular import panels as v25, diffs

panels = {
    **v25,
    "Fibroblast": ["FAP", "PDPN", "THY1", "PDGFRA", "COL14A1", "DPT"],
    "Fibroblast activation": ["FAP", "POSTN", "CTHRC1", "TNC", "COL11A1"],
    "Keratin response": ["KRT6A", "KRT6B", "KRT7", "KRT17", "KRT23", "KRT80"],
    "Gland": ["TFF1", "TFF2", "MUC5AC", "MUC6", "AQP5", "CLDN18", "KRT7", "PGC"],
    "Barrier": ["CLDN1", "CLDN4", "TJP1", "OCLN", "CDH1", "EPCAM"],
    "Basal": ["KRT5", "KRT14", "TP63", "KRT15", "KRT19"],
    "Repair": ["AREG", "EREG", "HBEGF", "TGFA", "EGFR"],
    "Epithelium": ["KRT8", "KRT18", "EPCAM", "KRT19"],
    "Skin differentiation": ["FLG", "LOR", "IVL", "KRT1", "KRT10"],
    "Stromal identity": ["DCN", "LUM", "PDGFRA", "COL14A1", "DPT"],
    "Enterocyte": ["ALPI", "SI", "APOA4", "FABP1", "VIL1"],
    "Remodelling": ["MMP1", "MMP3", "MMP9", "MMP10", "TIMP1"],
    "Plasma identity": ["MZB1", "JCHAIN", "TNFRSF17", "IGKC", "SDC1"],
    "Myeloid activation": ["FCGR1A", "IL1B", "TREM1", "CXCL8", "S100A8", "S100A9"],
}
# Common projection. All weights learned using delta covariance, withholding one organ at a time.
common = [
    "Adhesion",
    "Junctions",
    "Myeloid",
    "Plasma",
    "Interferon",
    "CXCL9/10",
    "Collagen",
    "Fibroblast activation",
]
lining = ["Keratin response", "Barrier", "Gland"]
checks = [
    "Cytotoxic",
    "Pan-immune",
    "Myeloid stress",
    "Complement",
    "Mediators",
    "Stromal identity",
    "Repair",
    "Basal",
    "Injury",
    "Skin differentiation",
    "Enterocyte",
    "Remodelling",
]
