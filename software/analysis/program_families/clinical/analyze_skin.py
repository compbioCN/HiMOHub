from common import *


def mat(k, key="rank"):
    return pd.read_csv(out / f"{k}_{key}.tsv.gz", sep="\t", index_col=0).T


p = pd.read_csv(root / "cohort_inventory/therapy/series_pairs.tsv", sep="\t").set_index("pair")


def samples(k):
    u = p[p.series == "GSE" + k]
    assert u.index.is_unique
    return u


a = samples("201827_Secukinumab_84")
b = samples("201827_Secukinumab_364")
z = samples("201827_Placebo_84")
g = a.join(b, how="inner", rsuffix="_52")
assert len(g) == 27 and (g.L0 == g.L0_52).all() and (g.N0 == g.N0_52).all()
x = mat("201827", "intensities")
r = mat("201827")
m = pd.read_csv(root / "program_transfer/skin/programs.tsv", sep="\t")
sig = {k: v.split(",") for k, v in zip(m.program, m.panel)}
signal = r[sig["SK1"]].mean(axis=1)
assert np.allclose(
    np.sort(signal[a.L0]), np.sort(get("skin").query('program=="SK1" & group=="Sec12"').L0)
)
d = g[["L0", "N0", "Lt", "Nt", "Lt_52", "Nt_52"]].apply(lambda y: signal[y].values)
d.columns = ["L0", "N0", "L12", "N12", "L52", "N52"]
d["person"] = np.arange(len(d)) + 1
for t in ["12", "52"]:
    d["current" + t] = d["L" + t] - d["N" + t]
    d["baseline" + t] = d["L" + t] - d.N0
    d["switch" + t] = ((d["current" + t] > 0) & (d["baseline" + t] <= 0)).astype(int)
print(pd.crosstab(d.switch12, d.switch52))
save(d, "long_skin")


def difference(x, g, a, b):
    return x.loc[g[a]].to_numpy() - x.loc[g[b]].to_numpy()


def screen(x, g):
    t = pd.DataFrame(index=x.columns)
    for w, col in zip(["0", "12", "52"], [("L0", "N0"), ("Lt", "Nt"), ("Lt_52", "Nt_52")]):
        y = difference(x, g, *col)
        t["gap" + w] = y.mean(axis=0)
        q = ss.ttest_1samp(y, 0, axis=0)
        t["p" + w] = np.nan_to_num(q.pvalue, nan=1.0)
        t["q" + w] = ss.false_discovery_control(t["p" + w])
    for part in ["L", "N"]:
        aa = difference(x, a, part + "t", part + "0")
        bb = difference(x, z, part + "t", part + "0")
        t[part + "12"] = aa.mean(0) - bb.mean(0)
        t[part + "q"] = ss.false_discovery_control(
            np.nan_to_num(ss.ttest_ind(aa, bb, equal_var=False, axis=0).pvalue, nan=1.0)
        )
    pos = np.array(
        [np.where(t["gap" + w] > 0, t["p" + w] / 2, 1 - t["p" + w] / 2) for w in ["0", "12", "52"]]
    )
    t["pJoint"] = np.minimum(1, 2 * np.minimum(pos.max(0), (1 - pos).max(0)))
    t["qJoint"] = ss.false_discovery_control(t.pJoint)
    t["pos"] = t.gap0 > 0
    return t.rename_axis("gene").reset_index()


w = screen(x, g)
print(w[w.qJoint < 0.05].pos.value_counts(), w[w.Nq < 0.05].shape)
print(
    w.nsmallest(24, "qJoint")[["gene", "gap0", "gap12", "gap52", "L12", "N12", "qJoint"]]
    .round(4)
    .to_string(index=False)
)
oldset = pd.read_csv(root / "program_discovery/discovery/sets.tsv", sep="\t")
for row in oldset.itertuples():
    genes = row.genes.split("|")
    if len(set(genes) & set(r.columns)) >= 0.8 * len(genes):
        sig[row.key] = [j for j in genes if j in r.columns]
scores = pd.DataFrame({k: r.reindex(columns=v).mean(1) for k, v in sig.items()})
q = screen(scores, g)
print(q[["gene", "gap0", "gap12", "gap52", "L12", "N12", "qJoint"]].round(3))
save(q, "skin_programs")
save(
    pd.DataFrame([(k, j) for k, s in sig.items() for j in s], columns=["program", "gene"]),
    "signature",
)
for label, sub in [("up", w[(w.qJoint < 0.05) & w.pos]), ("down", w[(w.qJoint < 0.05) & ~w.pos])]:
    sig[label] = sub.gene.to_list()
for k in ["268958", "178228"]:
    v = mat(k)
    for h in p[p.series.str.startswith("GSE" + k)].series.unique():
        u = samples(h[3:])
        print(h, len(u), u.Nt.notna().sum())
        if u.Nt.isna().any():
            continue
        y = difference(v, u, "Lt", "Nt")
        w[h + "_gap"] = w.gene.map(pd.Series(y.mean(0), index=v.columns))
        w[h + "_p"] = w.gene.map(pd.Series(ss.ttest_1samp(y, 0).pvalue, index=v.columns))
        for label in ["up", "down"]:
            if not sig[label]:
                continue
            rr = y[:, v.columns.isin(sig[label])].mean(1)
            print(label, len(rr), rr.mean(), ss.ttest_1samp(rr, 0))
save(w, "skin_screen")
