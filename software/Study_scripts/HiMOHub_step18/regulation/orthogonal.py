from pathlib import Path

exec(Path("regulation/run.py").read_text().split("rows=[];pair=[]")[0])
res = []
for gene, g in zip(col.gene, col.cluster):
    if g == "Fibroblast":
        continue
    for tag in [a, b]:
        t = design(tag, g, gene)
        s = group(tag, "Total").loc[t.index]
        c = group(tag, g).loc[t.index]
        k = panels["Local"]
        cnt = lambda d: np.rint((np.exp2(d[k]) - 1).mul(d.depth, axis=0) / 1e6)
        rest = cnt(s) - cnt(c)
        assert rest.min().min() >= 0
        ok = ((s.depth - c.depth) >= 1e4) & ((s.dn - c.dn) >= 20)
        t = t[ok].copy()
        y = np.log2(1 + 1e6 * rest[ok].div((s.depth - c.depth)[ok], axis=0))
        t["l"] = local(y)
        r = model(t)
        if r:
            res.append(dict(gene=gene, lineage=g, series="A" if tag == a else "B", **r))
d = pd.DataFrame(res)
d["q"] = d.groupby("series").p.transform(st.false_discovery_control)
m = col[["gene", "cluster"]].rename(columns={"cluster": "lineage"})
for tag in ["A", "B"]:
    u1 = d[d.series == tag].drop(columns="series")
    m = m.merge(
        u1.rename(columns={k: k + "_" + tag for k in ["n", "beta", "lo", "hi", "p", "q"]}),
        on=["gene", "lineage"],
        how="left",
    )
m["joint_p"] = np.where((m.beta_A * m.beta_B) > 0, np.maximum(m.p_A, m.p_B), 1.0)
m["joint_q"] = st.false_discovery_control(m.joint_p)
save(m, "Other_lineages")
print(m.sort_values("joint_q").head(5).round(4).to_string(index=False))
print(m[m.gene.isin(["KSR1", "JAK2"])].round(4).to_string(index=False))
