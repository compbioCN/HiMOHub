"""Independent-gene, stratified patient contrasts. No marker weights fitted to the test cohorts."""

from utilities import *

raw = pd.read_pickle(R / "regulatory_evidence/paired/inputs.pkl")
ex = pd.read_pickle(W / "holdout/data/score.pkl")
p = {
    r.panel: r.genes.split(", ")
    for r in pd.read_table(W / "clinical/public/Markers.tsv").itertuples()
}
keys = ["S100", "Early", "Tcell"]
assert len(set(sum([p[k] for k in keys + ["Local"]], []))) == sum(
    len(p[k]) for k in keys + ["Local"]
)


def score(y):
    return pd.DataFrame(
        {
            k: z(z(y[[g for g in p[k] if g in y and y[g].std() > 0]]).mean(1))
            for k in keys + ["Local"]
        }
    )


frames = {}
rows = []
single = []
for pair, n in [
    (("14509", "0"), "Psoriasis"),
    (("148877", "D-07"), "Stable COPD"),
    (("148871", "SCREENING"), "Acute COPD"),
]:
    b, l = raw[pair]
    frames[n] = score(l).join(score(b).add_prefix("b_"))
for dx, j in m.groupby("dx"):
    frames["IBDome " + dx] = score(Y.loc[j.site_idx].set_axis(j.index))
for n, d in frames.items():
    g = q[n]
    d["low"] = g.low
    d["high"] = g.high
    assert np.allclose(d.Local, g.l)
    if "b_Local" in d:
        assert np.allclose(d.b_Local, g.b)
for k in ["CD", "COPD"]:
    d = ex[k].copy()
    d["low"] = d.blood_low
    d["high"] = d.local_high
    frames["Test " + k] = d
for n, d in frames.items():
    for side in ["", "b_"]:
        if side + "S100" in d:
            d[side + "Joint"] = z(d[[side + k for k in keys]].mean(1))
    assert not d.isna().any().any()


# Equal weight per study stratum, comparisons within study. Patient bootstrap within study and phenotype.
def ar(x):
    return (x[:, None] > x[None, :]).astype(float) + 0.5 * (x[:, None] == x[None, :])


def auc(x, n1):
    r = ar(x)[:n1, n1:]
    u = rng.integers(n1, size=(4000, n1))
    v = rng.integers(r.shape[1], size=(4000, r.shape[1]))
    return r.mean(), r[u[:, :, None], v[:, None, :]].mean((1, 2))


for g, ns in [
    ("Skin and sputum", list(frames)[:3]),
    ("Intestinal RNA", list(frames)[3:5]),
    ("External RNA", list(frames)[5:]),
]:
    for k in keys + ["Joint"]:
        holder = []
        for n in ns:
            d = frames[n]
            t = d[d.low].sort_values("high", ascending=False)
            n1 = int(t.high.sum())
            m0 = len(t) - n1
            if k == "Joint":
                print(n, n1, m0)
            y = t[k].to_numpy()
            z1 = st.rankdata(y)
            assert n1 > 0 and m0 > 0
            a, bs = auc(y, n1)
            rowsel = rng.random((25000, len(y))).argsort(1)[:, :n1]
            perm = (z1[rowsel].sum(1) - n1 * (n1 + 1) / 2) / (n1 * m0)
            l, h = np.quantile(bs, [0.025, 0.975])
            single.append(
                dict(
                    study=n,
                    program=k,
                    n_Local=n1,
                    n_Lower=m0,
                    auc=a,
                    lo=l,
                    hi=h,
                    p=st.mannwhitneyu(y[:n1], y[n1:]).pvalue,
                )
            )
            holder.append(("Local RNA", n, a, bs, perm))
            if "b_" + k in t:
                v = t["b_" + k].to_numpy()
                z2 = st.rankdata(v)
                perm2 = (z2[rowsel].sum(1) - n1 * (n1 + 1) / 2) / (n1 * m0)
                # restore paired draws in both materials
                u = rng.integers(n1, size=(4000, n1))
                ii = rng.integers(m0, size=(4000, m0))

                def boot(x):
                    return ar(x)[:n1, n1:][u[:, :, None], ii[:, None, :]].mean((1, 2))

                b = ar(v)[:n1, n1:].mean()
                holder.append(("Blood RNA", n, b, boot(v), perm2))
                holder.append(("Local minus blood", n, a - b, boot(y) - boot(v), perm - perm2))
        for kind in sorted(set(x[0] for x in holder)):
            pick = [x for x in holder if x[0] == kind]
            mu, bs, perm = [np.mean([x[i] for x in pick], axis=0) for i in [2, 3, 4]]
            l, h = np.quantile(bs, [0.025, 0.975])
            center = 0 if kind == "Local minus blood" else 0.5
            pv = (1 + (abs(perm - center) >= abs(mu - center) - 1e-9).sum()) / 25001
            rows.append(
                dict(
                    cohorts=g,
                    source=kind,
                    program=k,
                    studies=len(ns),
                    n=sum(int(frames[n].low.sum()) for n in ns),
                    estimate=mu,
                    lo=l,
                    hi=h,
                    p=pv,
                )
            )
save(single, "Profile_by_study")
d = save(rows, "Profile_programs")
print(d.round(4).to_string(index=False))
aa = pd.read_pickle(D / "patients.pkl")[0]
aa = aa.join(pd.concat([frames["IBDome " + k] for k in ["CD", "UC"]])[keys + ["Joint"]])
results = []
for k in keys + ["Joint"]:
    for name, t in [
        ("All low", aa[aa.low]),
        ("Low biopsy", aa[aa.low & ~aa.resected.astype(bool)]),
    ]:
        for mod, c in [("Serum", ["b"]), ("Serum and local", ["b", "l"])]:
            rr = fit(t, "injury", k, base + ["uc"] + c, scalex=True)
            results.append(dict(program=k, subset=name, adjustment=mod, **rr))
print(save(results, "Profile_injury").round(4).head(4))


aux = []
for wk in [6, 22]:
    t = pd.read_pickle(D / "segment.pkl")[(wk, "Persistent")].copy()
    t["independent_RNA"] = t[["gap_" + k for k in keys]].mean(1) / frames["Test CD"][keys].mean(
        1
    ).std(ddof=0)
    cov = ["active_base", "induction", "b_Local"] + (["maintenance"] if wk == 22 else [])
    for adj, g in [("Blood", cov), ("Blood and local contrast", cov + ["gap_Local"])]:
        rr = fit(t, "mean", "independent_RNA", g)
        aux.append(dict(week=wk, adjustment=adj, **rr))
print(save(aux, "Profile_followup").round(4))
