"""Read processed GEO data by exact assay IDs. Keep the reference atlas mask for all individual-cell reads."""

from clinical22.inspect_meta import m, src
import csv, gzip, json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats as st
from statsmodels.duration.hazard_regression import PHReg

D = Path(__file__).resolve().parent
Q = D / "private"
O = D / "public"
W = D.parent
R = W.parent
B = R / "cell_origin"
genes = {
    "Residency": "ITGAE CD69 CXCR6 ZNF683 ITGA1",
    "T17": "IL17A IL17F IL23R CCL20 IL22",
    "Effector": "GZMA GZMB GZMH PRF1 GNLY CCL5",
    "IFN": "IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1",
    "CXCL": "CXCL9 CXCL10",
    "T cells": "CD3D CD3E CD3G CD247 CD2 TRBC1 TRBC2 CD7",
    "S100": "S100A8 S100A9 S100A12 IL1B FCN1 VCAN",
    "C1Q": "C1QA C1QB C1QC",
    "MNP": "TYROBP FCER1G CSF1R AIF1 LST1",
    "Fibroblast": "IL6 CXCL1 CCL2 IL11 MMP3 CXCL8",
    "Stroma": "COL1A1 COL1A2 DCN LUM COL3A1 COL6A1",
    "Plasma": "MZB1 XBP1 JCHAIN SDC1 TNFRSF17",
    "IgG": "IGHG1 IGHG2 IGHG3 IGHG4",
    "IgA": "IGHA1 IGHA2",
    "Skin stress": "KRT6A KRT16 S100A7 DEFB4A SERPINB3 SPRR2D SPRR2A",
    "Gut injury": "DUOX2 DUOXA2 LCN2 REG1A REG1B",
}
genes = {k: v.split() for k, v in genes.items()}


def paths(k):
    return src[src.projects.eq("GEO/GSE" + k)].set_index("name").original_path


def md(k):
    return m[m.project.eq("GEO/GSE" + k)].set_index("sample_id")


def matrix(k):
    t = md(k)
    with gzip.open(paths(k).loc["GSE" + k + "_series_matrix.txt.gz"], "rt") as f:
        for line in f:
            if line.startswith("!Sample_description"):
                t["description"] = next(csv.reader([line], delimiter="\t"))[1:]
            if line.startswith("!series_matrix_table_begin"):
                break
        x = pd.read_table(f, index_col=0, comment="!")
        x.index = x.index.astype(str)
        assert list(x.columns) == list(t.index)
    return x, t


def array(k, mp):
    x, t = matrix(k)
    mapping = mp[mp.platform.eq(t.platform.unique().item())].set_index("feature").symbol
    assert mapping.index.is_unique
    return x.groupby(mapping).median().T, t


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


def export(x, n, by=None):
    if by:
        x["q"] = x.groupby(by).p.transform(st.false_discovery_control)
    x.to_csv(O / ("Recall23_" + n + ".tsv"), sep="\t", float_format="%.10g", index=False)
    return x


def test(x):
    x = x.dropna()
    res = st.ttest_1samp(x, 0)
    return [len(x), int((x > 0).sum()), x.mean(), *res.confidence_interval(), res.pvalue]


def extract():
    mp = pd.read_table(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
    d = {k: array(k, mp) for k in ["30768", "53306", "59071", "179285"]}
    k = "229605"
    x, t = matrix(k)
    print(t.description.iloc[41:52].to_list(), t[t.description == "SAMPLE 46"].title.to_list())
    t = t[t.description.str.strip().str.upper() != "SAMPLE 46"].copy()
    x = x.rename(index={"HOBIT": "ZNF683", "CD103": "ITGAE"}).loc[:, t.index]
    assert x.index.is_unique and x.min().min() >= 0
    d[k] = np.log2(1 + x.T), t
    k = "169360"
    t = md(k)
    en = pd.read_table(R / "reference_atlas/core/ensembl.tsv").set_index("id").gene
    x = pd.read_table(paths(k).iloc[1], index_col=0, compression="gzip")
    assert list(t.title.str.replace(" ", "")) == list(x.columns)
    d[k] = x.groupby(en).median().T.set_axis(t.index), t
    k = "122612"
    t = md(k)
    f = paths(k).loc["GSE122612_raw_counts_GRCh38.p13_NCBI.tsv.gz"]
    x = pd.read_table(f, compression="gzip", index_col=0)
    assert set(x.columns) == set(t.index)
    sy = (
        pd.read_table(
            src[src.name.eq("Human.GRCh38.p13.annot.tsv.gz")].original_path.item(),
            compression="gzip",
            usecols=["GeneID", "Symbol"],
        )
        .set_index("GeneID")
        .Symbol
    )
    y = x.groupby(sy).sum().div(x.sum()) * 1e6
    d[k] = np.log2(1 + y.T.loc[t.index]), t
    for c, (v, a) in d.items():
        assert v.index.equals(a.index)
        print(
            c,
            v.shape,
            "range",
            v.min().min(),
            v.max().max(),
            {j: len(set(g) & set(v)) for j, g in genes.items()},
        )
    pd.to_pickle(d, Q / "study.pkl")


if __name__ == "__main__":
    extract()
