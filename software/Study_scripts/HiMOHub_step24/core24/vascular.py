panels = {
    "Junctions": ["CLDN5", "ESAM", "CDH5", "JAM2"],
    "Adhesion": ["VCAM1", "SELE", "SELP", "ICAM1"],
    "CXCL9/10": ["CXCL9", "CXCL10"],
    "Endothelium": ["PECAM1", "VWF", "KDR", "EMCN"],
    "Mediators": ["IL6", "CXCL1", "CCL2", "IL11", "MMP3"],
    "Secretory": ["MZB1", "XBP1", "SEC11C", "ERN1", "SSR4", "FKBP11"],
    "Myeloid stress": ["S100A8", "S100A9", "S100A12", "IL1B", "VCAN"],
    "Injury": ["DUOX2", "DUOXA2", "LCN2", "REG1A", "REG1B"],
    "Complement": ["C1QA", "C1QB", "C1QC"],
    "Residency": ["ITGAE", "CD69", "CXCR6", "ZNF683", "ITGA1"],
    "Type 17": ["IL17A", "IL17F", "IL23R", "CCL20", "IL22"],
}
diffs = {
    "Vascular vs CXCL": ["Junctions", "CXCL9/10"],
    "Vascular vs adhesion": ["Junctions", "Adhesion"],
    "Complement vs CXCL": ["Complement", "CXCL9/10"],
    "Residency vs T17": ["Residency", "Type 17"],
}
