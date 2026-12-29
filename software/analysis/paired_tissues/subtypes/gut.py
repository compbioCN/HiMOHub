from trial import *


def score_site(num):
    key = f"x010_00{num}_CDstatus"
    sub = pd.read_pickle(D / "specs" / (key + ".pkl"))
    counts = sub.groupby(["sid", "cluster"]).n.sum().unstack(fill_value=0)
    src = D / "matrices" / key
    idx = read(src / "MonoMac.donors").set_index("sid")
    gs = read(src / "genes.tsv").gene
    t = read(src / "T.donors").set_index("sid")
    M = np.fromfile(src / "MonoMac.bin", dtype="<i4").reshape(-1, len(gs))
    dep = M.sum(1)
    v = idx[["donor", "group"]].copy()
    v["T"] = counts.filter(regex="^T[.]").sum(1)
    v["M"] = counts.filter(regex="^MonoMac[.]").sum(1)
    v["MonoMacDepth"] = dep
    v = v.loc[v.index.intersection(t.index)].query("M>=40 and T>=100")
    assert t.loc[v.index].donor.equals(v.donor) and t.loc[v.index].group.equals(v.group)
    tab = pd.DataFrame(
        {
            k: counts.reindex(columns=[f"T.{j:02d}" for j in js], fill_value=0).sum(1)
            for k, js in tc.items()
        }
    ).loc[v.index]
    tab = np.log2(tab[groups] + 0.5)
    x = standard(v, tab.sub(tab.mean(1), axis=0))
    keep = list(np.intersect1d(genes, gs))
    a = np.log2(
        1
        + M[idx.index.get_indexer(v.index)][:, pd.Index(gs).get_indexer(keep)]
        * 1.0e6
        / v.MonoMacDepth.values[:, None]
    )
    y = standard(v, score(pd.DataFrame(a, columns=keep), mo))
    weight = read(P / "weights.tsv").set_index("feature").loading
    state = scalar(np.c_[x @ weight.loc[groups], y @ weight.loc[list(mo)]])
    d = pd.DataFrame(
        dict(group=v.group.values, T=state[:, 0], Myeloid=state[:, 1], Joint=scalar(state.sum(1))),
        index=v.donor,
    )
    if num == 4:
        assert np.allclose(d.Joint, pd.read_pickle("points.pkl").query("cohort=='CD'").Joint)
    return d


if __name__ == "__main__":
    i = score_site(4)
    j = score_site(5)
    d = i.join(j, how="inner", rsuffix="_gut")
    assert d.index.is_unique
    print(len(i), len(j), pd.crosstab(d.group, d.group_gut))
    print(d.corr())
    out = []
    for a in ["T", "Myeloid", "Joint"]:
        for b in ["T", "Myeloid", "Joint"]:
            y = d[b + "_gut"]
            z = d[a]
            out.append(
                dict(
                    blood=a,
                    ileum=b,
                    spearman=st.spearmanr(z, y).statistic,
                    spearman_p=st.spearmanr(z, y).pvalue,
                    **pair(z, y),
                )
            )
    print(save(out, "paired", True).round(4))
    vals = []
    for k, src in [("Blood", i), ("Ileum", j)]:
        for a in ["T", "Myeloid", "Joint"]:
            vals.append(
                dict(
                    scope=k,
                    measure=a,
                    n_case=src.group.sum(),
                    **coeff(src[a].values, sm.add_constant(src[["group"]]), "group"),
                )
            )
    print(save(vals, "inflammation", True).round(5))
    d.reset_index(drop=True).to_pickle("gut.pkl")
    rows = []
    for k in ["T", "Myeloid", "Joint"]:
        for src, v in [
            ("Blood", d[k]),
            ("Ileum", d[k + "_gut"]),
            ("Difference", d[k + "_gut"] - d[k]),
        ]:
            rows.append(
                dict(
                    measure=k,
                    scope=src,
                    n_case=d.group.sum(),
                    **coeff(v.values, sm.add_constant(d[["group"]]), "group"),
                )
            )
    print(save(rows, "matched", True).round(4))
