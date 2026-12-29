from core import *

d = pd.read_pickle(Q / "gut.pkl")
b = d[d.treatment == "Pre"].copy()
p = d[d.treatment == "Post"].copy()
both = b.groupby("donor").f.nunique().eq(2)
m = b.merge(p, on=["donor", "site"], validate="1:1")
a = m[m.donor.isin(both[both].index)]
panels.pop("Keratin")
j = b.groupby(["donor", "f"])[list(panels) + ["Joint"]].mean().unstack()
gap = j.xs(1, axis=1, level=1) - j.xs(0, axis=1, level=1)
t = a.groupby("donor").agg(f0=("f_x", "mean"), all=("f_y", "mean"), dx=("diagnosis_x", "first"))
t["CD"] = t.dx.eq("CD").astype(int)
t = t.join(gap.add_prefix("gap_")).join(b.groupby("donor").Local.mean().rename("mu"))
s = []
rr = []
frames = {}
for typ, c in [("Persistent", 1), ("New", 0), ("All", None)]:
    u = a.copy() if c is None else a[a.f_x == c]
    f = t.join(u.groupby("donor").f_y.mean().rename("post"), how="inner")
    for k in ["Local", "S100", "Early", "Tcell", "Joint"]:
        for model, covar in (
            [("Original", ["f0", "CD"]), ("Plus mean", ["f0", "CD", "mu"])]
            if k == "Local"
            else [("Original", ["f0", "CD"])]
        ):
            rr.append(
                dict(endpoint=typ, program=k, model=model, **reg(f, "gap_" + k, "post", covar))
            )
    x = sm.add_constant(f[["f0", "CD"]])
    for k in ["gap_Local", "post"]:
        f["r_" + k] = sm.OLS(f[k], x).fit().resid
    frames[typ] = f
    for dx, z in [("Both", f), *f.groupby("dx")]:
        h = u[u.donor.isin(z.index)]
        s.append(
            dict(
                endpoint=typ,
                diagnosis=dx,
                n=len(z),
                segments=len(h),
                involved=h.f_y.sum(),
                fraction=z.post.mean(),
            )
        )
pd.to_pickle(frames, Q / "gutmodel.pkl")
print(save(rr, "gut_followup").round(4).to_string(index=False))
print(save(s, "gut_sites"))
