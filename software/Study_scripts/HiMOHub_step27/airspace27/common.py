from pathlib import Path
import pandas as pd, numpy as np
from scipy import stats

D = Path(__file__).resolve().parent
W = D.parent
R = W.parent
Q = D / "private"
O = D / "public"
M = {
    "Capillary": "CA4 RGCC EMCN",
    "CA4": "CA4",
    "Venous": "ACKR1",
    "Adhesion": "ICAM1 VCAM1 SELE SELP",
    "Endothelium": "VWF PECAM1 CDH5 CLDN5",
    "Plasma": "MZB1 JCHAIN TNFRSF17",
    "IgG": "IGHG1",
    "Myeloid": "TYROBP CSF1R FCER1G",
    "IL1B": "IL1B",
    "C1Q": "C1QA C1QB C1QC",
    "Fibroblast": "DCN DPT PDGFRA COL14A1",
    "Activated stroma": "FAP POSTN TNC CTHRC1 COL11A1",
    "Collagen": "COL1A1 COL1A2 COL3A1 COL6A1",
    "Interferon": "IFIT1 IFI44L STAT1 MX1 ISG15",
    "CXCL9/10": "CXCL9 CXCL10",
    "T cells": "CD3D CD3E TRAC CD2",
}
E = {
    "Defense": "S100A7 S100A8 S100A9 PI3 LCN2 SERPINB3 SERPINB4",
    "S100 pair": "S100A8 S100A9",
    "Other defense": "S100A7 PI3 LCN2 SERPINB3 SERPINB4",
    "Gland": "TFF1 TFF2 MUC5AC MUC6 AQP5 CLDN18 KRT7 PGC",
    "Skin KRT": "KRT6A KRT6B KRT7 KRT23 KRT80",
    "Keratinocytes": "KRT1 KRT5 KRT14 KRT10 KRT15 KRT19",
}
keys = list(M)


def write(t, k, by=None):
    t = pd.DataFrame(t)
    if by is not None:
        assert t.p.notna().all()
        t["q"] = (
            t.groupby(by).p.transform(stats.false_discovery_control)
            if by
            else stats.false_discovery_control(t.p)
        )
    t.to_csv(O / f"Space27_{k}.tsv", sep="\t", index=False, float_format="%.10g")
    return t


def panel(x, genes):
    assert set(genes.split()) <= set(x.columns), set(genes.split()) - set(x.columns)
    return x[genes.split()].mean(1)


def summary(z):
    z = np.asarray(z)
    assert np.isfinite(z).all()
    r = stats.ttest_1samp(z, 0)
    return dict(
        units=len(z),
        positive=int((z > 0).sum()),
        beta=z.mean(),
        lo=r.confidence_interval().low,
        hi=r.confidence_interval().high,
        p=r.pvalue,
    )


def read(k):
    return pd.read_table(O / f"Space27_{k}.tsv")
