from panels22 import *

a, m, e = pd.read_pickle(Q / "uc.pkl")
panels.pop("Ig")
labels = a.set_index("unit", append=True).group.reset_index()
paired = set(a.loc[a.group == "UC_FU", "unit"])
ct = a[a.group == "NotIBD"].index.to_list()
ct_test = np.random.default_rng(522).choice(ct, 30, replace=False)
train = a[(~a.unit.isin(paired)) & (~a.index.isin(ct_test))]
pre = a[a.unit.isin(paired) & (a.group == "UC_Base")].sort_values("unit")
post = a[a.unit.isin(paired) & (a.group == "UC_FU")].sort_values("unit")
assert (
    pre.unit.to_list() == post.unit.to_list()
    and len(pre) == 73
    and len(train) == 193
    and train.unit.is_unique
)
X = pd.DataFrame(
    dict(
        intercept=1,
        uc=a.group.ne("NotIBD").astype(float),
        female=a.gender.eq("Female").astype(float),
        age=a.age.astype(float),
        caucasian=a.race.eq("Caucasian").astype(float),
    )
)
X = X.join(
    pd.get_dummies(
        a.index.str.split("_").str[-1], prefix="pos", drop_first=True, dtype=float
    ).set_axis(a.index)
).join(
    pd.get_dummies(a.index.str[:6], prefix="block", drop_first=True, dtype=float).set_axis(a.index)
)
assert np.linalg.matrix_rank(X.loc[train.index]) == X.shape[1]
week = post["time point"].str.extract(r"(\d+)wk")[0].astype(int).to_numpy()
w52 = week == 52
signs = []
long = []
versus = []
centers = []
priv = {}
for region in ["TSS", "body_other"]:
    ei = e[e.region == region]
    values = m[ei.index]
    mu = values.loc[train.index].mean()
    sd = values.loc[train.index].std().clip(lower=0.01)
    zz = (values - mu) / sd
    coeff = pd.DataFrame(
        np.linalg.lstsq(X.loc[train.index], zz.loc[train.index], rcond=None)[0],
        index=X.columns,
        columns=zz.columns,
    )
    residual = zz - X.drop(columns="uc") @ coeff.drop(index="uc")
    scores = {}
    for k, genes in panels.items():
        g = ei[ei.symbol.isin(genes)].copy()
        v = coeff.loc["uc", g.index] / g.symbol.map(g.symbol.value_counts())
        r = residual[g.index] @ v
        scores[k] = (r - r.loc[train.index].mean()) / r.loc[train.index].std(ddof=0)
        for p, x in v.items():
            signs.append(
                dict(
                    region=region,
                    program=k,
                    gene=g.at[p, "symbol"],
                    probe=p,
                    weight=x,
                    train_mean=mu[p],
                    train_sd=sd[p],
                    effect=coeff.loc["uc", p],
                )
            )
        centers.append(
            dict(
                region=region,
                program=k,
                genes=g.symbol.nunique(),
                cpg=len(g),
                ref_n=30,
                ref=scores[k].loc[ct_test].mean(),
                paired_n=len(pre),
                baseline=scores[k].loc[pre.index].mean(),
                follow=scores[k].loc[post.index].mean(),
            )
        )
    obs = pd.DataFrame(scores)
    priv[region] = (obs, coeff, pre, post, ct_test)
    for scope, ok in [("All", np.ones(len(pre), bool)), ("Week 52", w52)]:
        z0 = obs.loc[pre.index[ok]].reset_index(drop=True)
        z1 = obs.loc[post.index[ok]].reset_index(drop=True)
        c = obs.loc[ct_test].reset_index(drop=True)
        for key in panels:
            for estim, est in [
                ("Baseline", compare(z0[key], c[key])),
                ("Follow-up", compare(z1[key], c[key])),
                ("Paired change", test(z1[key] - z0[key])),
            ]:
                long.append(dict(region=region, scope=scope, program=key, measure=estim, **est))
        for i, key in enumerate(panels):
            for key2 in list(panels)[i + 1 :]:
                h = key + " vs " + key2
                d = z1 - z0
                for estim, est in [
                    ("Follow-up", compare(z1[key] - z1[key2], c[key] - c[key2])),
                    ("Paired change", test(d[key] - d[key2])),
                ]:
                    versus.append(dict(region=region, scope=scope, program=h, measure=estim, **est))
save("Rectal_weights", signs)
print(save("Rectal_reference", centers).round(2).to_string(index=False))
m0 = save("Rectal_follow", long, ["region", "scope"])
print(m0.query("region=='TSS' and scope=='All'").round(4).to_string(index=False))
v = save("Rectal_contrasts", versus, ["region", "scope"])
print(v.query("region=='TSS' and q<.05 and scope=='All'").round(4).to_string(index=False))
pd.to_pickle(priv, Q / "methscores.pkl")
# Paired location-by-program contrast, repeated on exactly the same genes at both annotations.
cross = []
for mode in ["Full", "Shared genes"]:
    layers = {}
    for loc, (obs, coeff, _, _, _) in priv.items():
        if mode == "Shared genes":
            ann = e[e.region == loc]
            ann = ann[ann.symbol.isin(e[e.region != loc].symbol)]
            zz = (m[coeff.columns] - m.loc[train.index, coeff.columns].mean()) / m.loc[
                train.index, coeff.columns
            ].std().clip(lower=0.01)
            rr = zz - X.drop(columns="uc") @ coeff.drop(index="uc")
            scores = {}
            for k, genes in panels.items():
                g = ann[ann.symbol.isin(genes)]
                v = coeff.loc["uc", g.index] / g.symbol.map(g.symbol.value_counts())
                r = rr[g.index] @ v
                scores[k] = (r - r.loc[train.index].mean()) / r.loc[train.index].std(ddof=0)
            obs = pd.DataFrame(scores)
        layers[loc] = obs.loc[post.index].reset_index(drop=True) - obs.loc[pre.index].reset_index(
            drop=True
        )
    for scope, ok in [("All", np.ones(len(pre), bool)), ("Week 52", w52)]:
        for i, key in enumerate(panels):
            for key2 in list(panels)[i + 1 :]:
                s = layers["TSS"].loc[ok, key] - layers["TSS"].loc[ok, key2]
                b = layers["body_other"].loc[ok, key] - layers["body_other"].loc[ok, key2]
                cross.append(
                    dict(
                        scope=scope,
                        genes=mode,
                        program=key + " vs " + key2,
                        tss=s.mean(),
                        other=b.mean(),
                        **test(s - b),
                    )
                )
cr = save("Rectal_interaction", cross, ["scope", "genes"])
print(cr[cr.program.str.contains("Stress vs Cytotoxic")].to_string(index=False))
