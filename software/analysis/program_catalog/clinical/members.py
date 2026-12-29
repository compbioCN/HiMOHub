from skin import *

s = ["GSE178228_Ixekizumab_28", "GSE201827_Secukinumab_84", "GSE268958_Brodalumab_84"]
pp = read(top / "cohort_inventory/therapy/series_pairs.tsv")
G = read(data / "matched_genes.tsv")
points = []
rows = []
for series in s:
    k = series.split("_")[0][3:]
    x = pd.read_csv(prev / "data" / f"{k}_rank.tsv.gz", sep="\t", index_col=0).T
    g = pp[pp.series.eq(series)]
    diff = x.loc[g.Lt].reset_index(drop=True) - x.loc[g.L0].reset_index(drop=True)
    for u in G.itertuples():
        gs = u.genes.split("|")
        for gene in gs:
            one = diff[gene].values
            other = diff[sorted(set(gs) - {gene})].mean(1).values
            rows.append([k, u.program, gene, len(g), one.mean(), other.mean(), *comp(one - other)])
            points.extend(
                [[k, u.program, gene, j, l, h] for j, (l, h) in enumerate(zip(one, other))]
            )
a = pd.DataFrame(rows, columns="geo program gene n single other delta lo hi p".split())
save(a, "contrast_members")
b = a.pivot(index=["program", "gene"], columns="geo", values=["single", "other", "delta", "p"])
b.columns = [j + "_" + l for j, l in b.columns]
b = b.reset_index()
d = b.filter(regex="^single_").values
e = b.filter(regex="^other_").values
w = b.filter(regex="^p_").values
b["p_max"] = np.where(
    ((d > 0).all(1) & (e < 0).all(1)) | ((d < 0).all(1) & (e > 0).all(1)), w.max(1), 1
)
b["q"] = fdr(b.p_max)
save(b, "opposed")
print(len(b), b.nsmallest(9, "q").round(4).to_string())
print(a.query("gene=='PDPN'"))
save(
    pd.DataFrame(points, columns="geo program gene i single other".split()).query(
        "program=='PF048' and gene=='PDPN'"
    ),
    "pdphon",
)
