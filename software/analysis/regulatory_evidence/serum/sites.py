from parts import *

rows = []
paired = []
u = add(load())
v = u[u.index_visit]
for region, y in [
    ("All", v),
    ("Colorectal biopsies", v[(v.resected == 0) & v.region.eq("colorectum")]),
    (
        "First colorectal biopsies",
        u[(u.resected == 0) & u.region.eq("colorectum")]
        .sort_values(["day", "tissue"])
        .drop_duplicates("person"),
    ),
]:
    k = ["age", "female", "IPSS"] + (["resected", "ileal"] if region == "All" else [])
    for dx, m in y.groupby("dx"):
        assert m.person.is_unique
        c = np.c_[m[k].values, m.center.eq("Berlin").astype(float).values]
        for a, b in [("MZB1", "DUOX2"), ("MZB1", "pathology"), ("DUOX2", "pathology")]:
            rows.append(
                dict(
                    region=region,
                    dx=dx,
                    a=a,
                    b=b,
                    n=len(m),
                    **fit(standard(m[a].values), standard(m[b].values), c),
                )
            )
t = pd.DataFrame(rows)
t["q"] = st.false_discovery_control(t.p)
save(t, "SiteModels")
for (region, a, b), f in t.groupby(["region", "a", "b"]):
    c, w = [f.set_index("dx").loc[j] for j in ["CD", "UC"]]
    gap = w.beta - c.beta
    se = np.hypot(c.se, w.se)
    df = f.df.min()
    paired.append(
        dict(
            region=region,
            a=a,
            b=b,
            gap=gap,
            lo=gap - st.t.ppf(0.975, df) * se,
            hi=gap + st.t.ppf(0.975, df) * se,
            p=2 * st.t.sf(abs(gap / se), df),
        )
    )
z = pd.DataFrame(paired)
z["q"] = st.false_discovery_control(z.p)
save(z, "SiteGaps")
print(t[["region", "dx", "a", "b", "n", "beta", "q"]].round(4).to_string(index=False))
print(z.round(4).to_string(index=False))
