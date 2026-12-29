from helpers import *
from scipy.optimize import linear_sum_assignment

d = df("donors")
v = read("viz/used.tsv", here9)
d = d.merge(v[["sid", "donor", "age_num", "sex"]], how="inner", validate="m:1")
r = []
p = []
for (key, c, dx), t in d.groupby(["p", "cluster", "contrast"]):
    t = t[t.age_num.notna() & t.sex.isin(["male", "female"])]
    x = t[t.dx != "Ref"]
    y = t[t.dx == "Ref"]
    if min(len(x), len(y)) < 5:
        continue

    def dif(k):
        return np.abs(x[k].to_numpy()[:, None] - y[k].to_numpy())

    def ratio(k):
        return np.abs(np.log2(x[k].to_numpy()[:, None] / y[k].to_numpy()))

    age = dif("age_num")
    prof = ratio("dn")
    umi = ratio("depth")
    dist = (prof + umi + age / 10) / 3
    mask = (age <= 10) & (prof <= 1) & (umi <= 1) & (x.sex.to_numpy()[:, None] == y.sex.to_numpy())
    i, j = linear_sum_assignment(np.where(mask, dist, 10000))
    u = mask[i, j]
    i = i[u]
    j = j[u]
    if len(i) < 5:
        continue
    a = x.iloc[i]
    b = y.iloc[j]
    assert not set(a.donor) & set(b.donor)
    for k in ["PF004", "PF011", "PF014", "PF016", "PF030", "E_DUOX", "C1Q", "lipid", "PF006"]:
        va = a[k].values
        vb = b[k].values
        sd = t[k].std()
        if not sd > 1e-5:
            continue
        delta = (va - vb) / sd
        effect = delta.mean()
        ci = st.t.ppf(0.975, len(delta) - 1) * st.sem(delta)
        r.append(
            [
                key,
                c,
                dx,
                k,
                len(i),
                effect,
                effect - ci,
                effect + ci,
                st.ttest_1samp(delta, 0).pvalue,
                st.wilcoxon(delta).pvalue if max(abs(delta)) > 0 else 1,
            ]
        )
        for ij in range(len(delta)):
            p.append(
                [
                    key,
                    c,
                    dx,
                    k,
                    ij,
                    a.sid.iloc[ij],
                    b.sid.iloc[ij],
                    age[i[ij], j[ij]],
                    prof[i[ij], j[ij]],
                    umi[i[ij], j[ij]],
                    va[ij],
                    vb[ij],
                    delta[ij],
                ]
            )
z = pd.DataFrame(r, columns="p cluster dx program n beta lo hi pval p_rank".split())
z["q"] = bh(z.pval)
z["q_rank"] = bh(z.p_rank)
put(z, "matched")
put(
    pd.DataFrame(
        p,
        columns="p cluster dx program pair ida idb age log_profiles log_umi case ref effect".split(),
    ),
    "matching",
)
print(
    z.query("q<.05")[["p", "cluster", "program", "n", "beta", "q", "q_rank"]].to_string(index=False)
)
