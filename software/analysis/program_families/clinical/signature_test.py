from common import *

s = rd("skin_screen").set_index("gene")
a = rd("signature").query("program=='SK1'").gene
z = pd.read_csv(out / "201827_intensities.tsv.gz", sep="\t", index_col=0)
p = pd.read_csv(root / "cohort_inventory/therapy/series_pairs.tsv", sep="\t")
d = p[p.series.isin(["GSE201827_Placebo_84", "GSE201827_Secukinumab_84"])]
m = z[d.N0].T
s["baseline_mean"] = m.mean()
s["baseline_sd"] = m.std()
s["SK1"] = s.index.isin(a)
s["hit"] = (s.Nq < 0.05) & (s.N12 < 0)
assert s.hit.sum() == 13 and s.SK1.sum() == 30
s["block"] = pd.qcut(s.baseline_mean, 10, labels=False) * 10 + pd.qcut(
    s.baseline_sd, 10, labels=False
)
blocks = s.groupby("block").agg(n=("hit", "size"), hits=("hit", "sum"), setsize=("SK1", "sum"))
assert blocks.hits.sum() == 13
rng = np.random.default_rng(1879)
B = 100000
v = np.zeros(B)
for b in blocks.itertuples():
    v += rng.hypergeometric(b.setsize, b.n - b.setsize, b.hits, size=B)
save(s.reset_index(), "skin_genes")
save(blocks.reset_index(), "gene_strata")
u = pd.DataFrame(dict(overlap=np.arange(14), permutations=np.bincount(v.astype(int), minlength=14)))
save(u, "gene_null")
print(v.mean(), v.max(), ss.hypergeom.sf(12, len(s), 30, 13))
b = rd("cross_trial").query("series=='GSE201827_Secukinumab_84'")
c = rd("cross_trial").query("series=='GSE201827_Placebo_84'")
for k in ["SK1", "SK17", "NL13", "T_IFN", "M_IFN"]:
    for z in [b, c]:
        g = z[z.score == k]
        print(k, len(g), sum((g.vs_base <= 0) & (g.gap > 0)), g.dN.mean(), g.nGenes.iloc[0])
