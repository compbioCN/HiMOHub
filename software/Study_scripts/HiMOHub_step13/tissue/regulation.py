from source import *

fa = load("families").query("blocks>=3 and sex_flag==False")
f = fa.assign(gene=fa.genes.str.split("|")).explode("gene")
m = load("gingiva_methylation")
a = m[m.symbol.notna() & ~m.symbol.str.contains(r"\|", na=False)].copy()
a["up"] = (a.q < 0.05) & (a.effect_173081 > 0)
a["down"] = (a.q < 0.05) & (a.effect_173081 < 0)
a["island_flag"] = a.island == "Island"
r = (
    a.groupby("symbol")
    .agg(
        n=("probe", "size"), n_island=("island_flag", "sum"), up=("up", "max"), down=("down", "max")
    )
    .reset_index()
    .rename(columns={"symbol": "gene"})
)
r["n_bin"] = pd.cut(r.n, [0, 1, 3, 7, 15, 31, 63, 127, 99999], labels=False)
r["island_bin"] = np.floor(4 * r.n_island / r.n).astype(int)
assert r.n_bin.isna().sum() == 0
ga = load("genetic_background")
rows = []
from scipy.signal import convolve

for family, g in f.groupby("family"):
    for data, context, match, nms in [
        (r, "methyl", ["n_bin", "island_bin"], ["up", "down"]),
        (
            ga,
            "genetics",
            ["coloc_test_q", "base_test_q", "interaction_test_q"],
            ["pp80", "base_q05", "interaction_q05"],
        ),
    ]:
        used = data[data.gene.isin(g.gene)]
        for target in nms:
            if len(used) < 5:
                continue
            null = np.array([1.0])
            exp = 0
            for k, z in used.groupby(match):
                group = data[(data[match].values == np.asarray(k)).all(axis=1)]
                n = len(group)
                pos = (group[target] > 0).sum()
                take = len(z)
                null = convolve(null, st.hypergeom.pmf(np.arange(take + 1), n, pos, take))
                exp += take * pos / n
            obs = used[used[target] > 0]
            rows.append(
                [
                    family,
                    g.lead.iloc[0],
                    context,
                    target,
                    len(used),
                    len(obs),
                    exp,
                    min(1, null[len(obs) :].sum()),
                    "|".join(obs.gene),
                ]
            )
t = pd.DataFrame(rows, columns="family lead context target n hit expected p genes".split())
save(bh(t), "associations")
print(t.nsmallest(11, "q").round(5).to_string(index=False))
g = load("genes80").query('model=="main" and trait=="IBD" and cell_class!="unannotated"')
z = g.merge(f[["family", "gene"]], on="gene")
save(z, "gwas_family")
tab = m.assign(
    label=np.where(
        (m.effect_173081 > 0) & (m.q < 0.05), "Up", np.where(m.q < 0.05, "Down", "None")
    ),
    island=m.island.fillna("No annotation"),
)
t = tab.groupby(["island", "label"]).size().unstack(fill_value=0).reset_index()
save(t, "cpg_region")
print(t)
