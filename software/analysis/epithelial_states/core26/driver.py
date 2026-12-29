from segments import *
from sources import setup

audit = []
stored = {}
tests = []
for info, x, _ in setup("282122"):
    h = info[-1]
    if h == "IBD NN":
        continue
    x["source"] = x.cluster.map(
        pd.read_table(W / "design/public/clusters.tsv").set_index("cluster").lineage
    )
    genes = ["S100A7", "S100A8", "S100A9", "PI3", "LCN2", "SERPINB3", "SERPINB4"]
    x["Defense"] = x[genes].sum(axis=1)
    group = ["donor", "site", "visit"]
    for g in ["Defense"] + genes:
        base = x.groupby(group)[g].sum()
        a = base.unstack("visit").dropna()
        for source in ["Epithelial", "MonoMac"]:
            y = x[x.source == source].groupby(group)[g].sum().reindex(base.index, fill_value=0)
            frac = (100 * y / base.where(base > 0)).unstack("visit").dropna()
            frac.columns = ["before", "after"]
            frac["unit"] = h
            stored.setdefault((g, source), []).append(frac)
k = pd.read_pickle(Q / "bowel.pkl").query('study=="GSE282122"').copy()
k["donor"] = k.pid.str.replace("GSE282122_", "")
for (g, s), v in stored.items():
    f = (
        pd.concat(v)
        .reset_index()
        .merge(
            k[["pid", "donor", "site", "region", "dx", "resolved", "prior"]],
            on=["donor", "site"],
            validate="1:1",
        )
    )
    if f.resolved.nunique() < 2 or f.groupby("resolved").pid.nunique().min() < 6:
        continue
    assert (f.prior == 1).all() and (f.resolved == f.unit.eq("IBD IN")).all()
    f["delta"] = f.after - f.before
    for model, extra in [("Change", []), ("Baseline adjusted", ["before"])]:
        z = estimate(f, "delta", "resolved", extra)
        if z:
            tests.append(dict(marker=g, source=s, model=model, **z))
out = save(tests, "cross_sources", "model")
print(out.query("marker=='Defense'").round(4).to_string(index=False))
