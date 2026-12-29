from source import *

s = load("cite_auc")
rs = []
tasks = ["CD8 vs CD4", "T.04 vs T.03", "T.07 vs T.05", "T.09 vs T.04"]
for label, k in zip(tasks, ["CD4/8", "CD45RO", "CD57", "CD25"]):
    x = s[s.contrast == label].pivot(index="library", columns="features", values="auroc")
    rs.append([label, k, x["all"].median(), x[k].median(), *summary(x["all"] - x[k])])
r = bh(pd.DataFrame(rs, columns="contrast marker auc_all auc_reference n mean lo hi p".split()))
save(r, "protein_class")
print(r.to_string(index=False))
s = load("expansion").query('cluster in ("T.05","T.07","T.10")')
rows = []
for panel, z in s.groupby("panel"):
    w = z.pivot(index=["donor", "visit"], columns="cluster", values="diff")
    for a, b in [("T.05", "T.07"), ("T.05", "T.10"), ("T.10", "T.07")]:
        d = (w[a] - w[b]).dropna().groupby(level=0).mean()
        rows.append([panel, a, b, *summary(d)])
r = bh(pd.DataFrame(rows, columns="panel a b n mean lo hi p".split()))
save(r, "clone_states")
print(r.to_string(index=False))
print(load("gingiva_parts").query("gene=='CXCL8'")[["term", "effect"]].to_string(index=False))
