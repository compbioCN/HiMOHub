from segments import *
from sources import setup

items = []
for info, x, _ in setup("282122"):
    if info[-1] == "IBD NN":
        continue
    x["source"] = x.cluster.map(
        pd.read_table(W / "design/public/clusters.tsv").set_index("cluster").lineage
    )
    genes = ["S100A7", "S100A8", "S100A9", "PI3", "LCN2", "SERPINB3", "SERPINB4"]
    x["Defense"] = x[genes].sum(axis=1)
    group = ["donor", "site", "visit"]
    t = x.groupby(group)[["Defense", "profiles"]].sum()
    t["tissue"] = t.Defense / t.profiles
    for s in ["Epithelial", "MonoMac"]:
        a = (
            x[x.source == s]
            .groupby(group)[["Defense", "profiles"]]
            .sum()
            .reindex(t.index, fill_value=0)
        )
        t[s + " fraction"] = a.profiles / t.profiles * 100
        t[s + " per cell"] = a.Defense / a.profiles.where(a.profiles >= 20)
        t[s + " total"] = a.Defense / t.profiles
    items.append(t)
d = pd.concat(items).drop(columns=["Defense", "profiles"])
k = pd.read_pickle(Q / "bowel.pkl").query('study=="GSE282122"').copy()
k["donor"] = k.pid.str.replace("GSE282122_", "")
rows = []
for key in d:
    f = (
        d[key]
        .unstack("visit")
        .dropna()
        .rename(columns={0: "before", 1: "after"})
        .reset_index()
        .merge(
            k[["pid", "donor", "site", "region", "dx", "resolved", "prior"]],
            on=["donor", "site"],
            validate="1:1",
        )
    )
    assert f.prior.eq(1).all()
    f["delta"] = f.after - f.before
    for arm, label in [(1, "Resolved"), (0, "Persistent")]:
        x = f[f.resolved == arm].groupby("pid")[["before", "after", "delta"]].mean()
        rows.append(
            dict(
                model=label,
                component=key,
                people=len(x),
                sites=int((f.resolved == arm).sum()),
                start=x.before.mean(),
                end=x.after.mean(),
                **summary(x.delta),
            )
        )
    for model, extra in [("Change", []), ("Baseline adjusted", ["before"])]:
        rows.append(dict(model=model, component=key, **estimate(f, "delta", "resolved", extra)))
z = save(rows, "cross_origin_changes", "model")
print(z[z.model.isin(["Resolved", "Baseline adjusted"])].round(4).to_string(index=False))
