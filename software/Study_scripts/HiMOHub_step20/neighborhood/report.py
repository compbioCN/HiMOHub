"""Tables in the sign convention used in panels G to L."""

from test import *

a = (
    dis(read("same/couple"))
    .query("ring=='Local'")
    .rename(columns={"organ": "src", "unit": "donor"})
)
b = read("same/grid")
b = b[b.group.isin(["lesion", "disease"]) & b.ring.eq("First")]
b = b.groupby(["src", "donor", "state", "program"]).fisher.mean().reset_index()
p = (
    pd.concat([a, b])
    .pivot(index=["src", "donor", "state"], columns="program", values="fisher")
    .reset_index()
)
r = []
for t in ["ECM", "Early", "Remodel"]:
    for src, sub in p[p.state == "CXCL"].groupby("src"):
        g = sub.dropna(subset=["IFN", t])
        v = (g.IFN - g[t]).values
        r.append(
            dict(
                src=src,
                level="Segmented" if src in ["Colon", "Kidney"] else "Spot",
                target="OAS3 ICAM1",
                reference=t,
                n=len(g),
                effect=v.mean(),
                r_target=np.tanh(g.IFN.mean()),
                r_reference=np.tanh(g[t].mean()),
            )
        )
t = pd.DataFrame(r)
h = pd.read_table(U / "Shared_contrast.tsv").query("state=='CXCL'")
for k, sub in t.groupby("reference"):
    assert np.allclose(sub.effect.mean(), -h[h.contrast.eq(k + " vs IFN")].effect.values[0])
print(t.groupby("reference").agg(n=("n", "sum"), effect=("effect", "mean")))
save(t, "Reference_by_study")
x = read("pooled")
x = (
    x[x.src.str.contains("Skin")]
    .pivot(index=["src", "donor", "ring", "state", "program"], columns="group", values="fisher")
    .reset_index()
)
z = x[x.ring.eq("First")].dropna(subset=["lesion", "reference"])
r = []
for (src, m, k), g in z.groupby(["src", "state", "program"]):
    d = g.lesion - g.reference
    if len(d) < 3:
        continue
    lo, hi = stats.t.interval(0.95, len(d) - 1, loc=d.mean(), scale=stats.sem(d))
    r.append(
        dict(
            src=src,
            state=m,
            program=k,
            n=len(g),
            reference=g.reference.mean(),
            lesion=g.lesion.mean(),
            effect=d.mean(),
            lo=lo,
            hi=hi,
        )
    )
save(pd.DataFrame(r), "Skin_by_study")
s = (
    read("scope")
    .groupby(["organ", "dx"])
    .agg(specimens=("unit", "nunique"), cells=("n", "sum"), myeloid_interface=("interface", "sum"))
    .reset_index()
)
save(s, "Segmented_scope")
print(s)
