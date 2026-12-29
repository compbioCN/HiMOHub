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
T = pd.read_table(V20 / "landscape/catalog.tsv").set_index("short").genes.str.split("|").to_dict()
names = {
    "Stress": "Epithelial stress",
    "Myeloid": "S100 response",
    "IFN": "IFN response",
    "Cytotoxic": "Cytotoxicity",
    "Cornified": "Cornification",
}
panels = {k: T[v] for k, v in names.items()}
import collections

count = collections.Counter(g for gg in panels.values() for g in gg)
print("overlap", [(a, b) for a, b in count.items() if b > 1])
panels = {k: [g for g in v if count[g] == 1] for k, v in panels.items()}
panels["Keratin"] = ["KRT6A", "KRT6B", "KRT16", "KRT17"]
panels["MNP"] = ["TYROBP", "FCER1G", "CSF1R", "AIF1", "LST1"]
panels["Effector"] = ["GZMA", "GZMB", "GZMH", "PRF1", "GNLY", "CCL5"]
panels["Tcell"] = ["CD3D", "CD3E", "CD3G", "CD247", "CD2", "TRBC1", "TRBC2", "CD7"]
panels["OAS"] = ["IFI44L", "OAS1", "OAS3", "IFIT1", "IFIT3", "ISG15", "MX1", "STAT1"]
panels["Differentiation"] = ["LOR", "LORICRIN", "FLG", "FLG2", "KRT1", "KRT10", "CDSN", "KRT2"]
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
    for label, p in panels.items():
        use = [u for u in p if u in z]
        a = z[use].mean(1)
        g[label] = (a - a.loc[b].mean()) / a.loc[b].std(ddof=0)
        cov.append(
            dict(
                study="GSE" + k,
                program=label,
                available=len(use),
                total=len(p),
                genes="|".join(use),
            )
        )
    assert not g.isna().any().any() and not g.duplicated(["who", "ref", "week"]).any()
    sc[k] = g
    pd.to_pickle(expr, D / "private/genes.pkl")
    pd.to_pickle(sc, D / "private/scores.pkl")
    print(k, len(g), [(h["program"], h["available"]) for h in cov if h["study"] == "GSE" + k])
pd.DataFrame(cov).to_csv(D / "public/Trajectory_genes.tsv", sep="\t", index=False)
