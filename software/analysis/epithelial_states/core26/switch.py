from segments import *
from sources import setup

co = []
tests = []
joint = []
private = {}
for c in ["278330", "228421", "282122"]:
    for info, x, _ in setup(c):
        x["source"] = x.cluster.map(
            pd.read_table(W / "design/public/clusters.tsv").set_index("cluster").lineage
        )
        genes = ["S100A7", "S100A8", "S100A9", "PI3", "LCN2", "SERPINB3", "SERPINB4"]
        x["Defense"] = x[genes].sum(axis=1)
        group = ["donor", "site", "visit"]
        n = x.groupby(group).profiles.sum()
        for gene in ["Defense"] + genes:
            d = x.pivot_table(
                index=group, columns="source", values=gene, aggfunc="sum", fill_value=0
            ).div(n, axis=0)
            d["All"] = d.sum(axis=1)
            if "MonoMac" not in d:
                d["MonoMac"] = 0
            d["Others"] = d["All"] - d.MonoMac - d.Epithelial
            a, b = [d.xs(v, level="visit").groupby("donor").mean() for v in [0, 1]]
            drops = a - b
            assert drops.notna().all().all()
            drops["Myeloid vs epithelial"] = drops.MonoMac - drops.Epithelial
            if gene == "Defense":
                private[info[-1]] = drops
            for j in ["All", "MonoMac", "Epithelial", "Others", "Myeloid vs epithelial"]:
                if drops[j].std() < 1e-10:
                    continue
                tests.append(
                    dict(
                        study=info[0],
                        cohort=info[-1],
                        family="Panel" if gene == "Defense" else "Genes",
                        gene=gene,
                        source=j,
                        people=len(a),
                        start=a[j].mean() if j in a else np.nan,
                        end=b[j].mean() if j in b else np.nan,
                        **summary(drops[j]),
                    )
                )
z = save(tests, "cross_switch", ["family", "cohort"])
g = private["IBD IN"]
s = private["PsO week 28"]
rng = np.random.default_rng(20261222)
for v in ["All", "Epithelial", "MonoMac", "Myeloid vs epithelial"]:
    t = st.ttest_ind(g[v], s[v], equal_var=False)
    l, h = t.confidence_interval()
    co.append(
        dict(
            measure=v,
            gut=len(g),
            skin=len(s),
            beta=g[v].mean() - s[v].mean(),
            lo=l,
            hi=h,
            p=t.pvalue,
        )
    )
print(save(co, "cross_switch_test").round(4).to_string(index=False))
pd.to_pickle(private, Q / "switch.pkl")
print(
    z.query('gene=="Defense" and cohort in ["IBD IN","PsO week 28"]')
    .round(4)
    .to_string(index=False)
)
