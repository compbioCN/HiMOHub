"""Independent RNA contrasts for individual IBD colocalization candidates."""

from context import *

g = load("gwas_family")
x = {a: [a] for a in sorted(g.gene.unique())}
d = plans[plans.disease_id.isin(["02.01", "02.02"]) & plans.compartment.isin(["Ileum", "Colon"])]
tests = analyze(x, "ibd_genes", d)
print(tests[tests.q < 0.05].sort_values("q").to_string(index=False))
print(g[["family", "gene", "strict_support"]].drop_duplicates().to_string(index=False))
print(tests.pivot_table("n", "family", ["dx", "site"]))
# Screen all eligible CD and UC candidates for replication in opposite directions at the two sites.
both = tests.pivot(
    index=["family", "dx"], columns="site", values=["p", "mean", "n", "direction"]
).dropna()
both.columns = ["_".join(j) for j in both.columns]
both["p"] = (
    both[["p_Colon", "p_Ileum"]]
    .max(axis=1)
    .where(both.direction_Colon * both.direction_Ileum < 0, 1.0)
)
both = bh(both.reset_index())
save(both, "ibd_opposing")
print(both[both.q < 0.05].to_string(index=False))
