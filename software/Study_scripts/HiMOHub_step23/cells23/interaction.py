"""Contrast matched trajectories across sites and within T cell subsets."""

from stats23 import *

d = {k: y for c, k, y in pd.read_pickle(Q / "matched.pkl") if c == "282122"}
a, b, c = [d[z] for z in ["CCR6 T", "C1Q macrophages", "WNT2B fibroblasts"]]
g = d["GZMK T"]
r = d["TRDC T"]
for q in [b, c, g, r]:
    assert q.key.equals(a.loc[q.index].key)
s = a[["donor", "diagnosis", "site", "history"]].copy()
s["CCR6"] = a.Gap
s["C1Q"] = b.Complement - b.Chemokine
s["WNT2B"] = c.Niche - c.Inflammatory
s["GZMK"] = g.Gap
s["TRDC"] = r.Gap
s["CCR6 vs GZMK"] = a.Gap - g.Gap
s["CCR6 vs TRDC"] = a.Gap - r.Gap
rows = []
for k in s.columns[4:]:
    for ref in ["II", "NN"]:
        q = s.loc[s.history.isin(["IN", ref])].dropna(subset=[k])
        if q.groupby("history").donor.nunique().min() < 6:
            continue
        rows.append(
            [
                k,
                "IN vs " + ref,
                len(q),
                q.donor.nunique(),
                q[q.history == "IN"].donor.nunique(),
                q[q.history == ref].donor.nunique(),
                *reg(q, q[k]),
            ]
        )
s.to_pickle(Q / "interactions.pkl")
o = frame(
    rows,
    "program history pairs people recovered comparator beta lo hi p",
    lambda i: "all",
    "interactions",
)
print(o.round(4).to_string(index=False))
