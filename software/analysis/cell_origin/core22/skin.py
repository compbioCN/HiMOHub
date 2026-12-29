from pathlib import Path
import pandas as pd, numpy as np, gzip

D = Path(__file__).resolve().parent
R = D.parents[1]
V20 = R / "regional_validation"
base = V20 / "follow/private"
skin = pd.read_pickle(base / "skin.pkl")
src = pd.read_table(R / "source_registry/tables/file_index.tsv")
anno = pd.read_table(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
ref = (
    pd.read_table(R / "reference_atlas/core/ensembl.tsv")
    .drop_duplicates("id", keep=False)
    .set_index("id")
    .gene
)
panels = {
    "Residency": "ITGAE CD69 CXCR6 ZNF683 ITGA1".split(),
    "T17": "IL17A IL17F IL23R CCL20 IL22".split(),
    "T markers": "CD3D CD3E CD3G CD247 CD2 TRBC1 TRBC2 CD7".split(),
    "IFN": "IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1".split(),
    "Barrier": "LCN2 DUOX2 DUOXA2 IFI27".split(),
    "Chemokine": "CXCL9 CXCL10".split(),
}
full = set(sum(panels.values(), []))
cov = []
expr = {}
sc = {}
for k, t in skin.items():
    f = src[src.projects == "GEO/GSE" + k].original_path.to_list()
    if k == "268958":
        y = pd.read_csv(f[1], sep=r"\s+", index_col=0)
        y = y.groupby(ref.reindex(y.index)).sum()
        y = np.log2(1 + y.div(y.sum()) * 1e6).T
        y = y.loc[t.title.str.split(",").str[0]].set_axis(t.index)
    else:
        with gzip.open(base / "GSE130588.gz" if k == "130588" else f[0], "rt") as f0:
            for l in f0:
                if l.startswith("!series_matrix_table_begin"):
                    break
            y = pd.read_table(f0, comment="!", index_col=0, low_memory=False)
        y.index = y.index.astype(str)
        mp = (
            anno[anno.platform.eq(t.platform.iloc[0]) & anno.symbol.isin(full)]
            .set_index("feature")
            .symbol
        )
        y = y.loc[y.index.isin(mp.index)]
        y = y.groupby(mp.reindex(y.index)).median().T
        y = y.loc[t.index]
    b = t[t.week == 0].index
    expr[k] = y[y.columns.intersection(full)]
    v = y.loc[b]
    y = y.loc[:, v.std(ddof=0) > 0.05]
    v = y.loc[b]
    z = (y - v.mean()) / v.std(ddof=0)
    z = z.replace([np.inf, -np.inf], np.nan).dropna(axis=1)
    g = (
        t[["donor_id", "treatment_raw", "week", "ref"]]
        .rename(columns={"donor_id": "who", "treatment_raw": "arm"})
        .copy()
    )
    g["arm"] = g.arm.replace({"": {"193128": "RGRN-305", "268958": "Brodalumab"}.get(k, "")})
    assert g.groupby("who").arm.nunique().max() == 1
    sc[k] = g
pd.to_pickle((expr, sc), D / "private/skin.pkl")
