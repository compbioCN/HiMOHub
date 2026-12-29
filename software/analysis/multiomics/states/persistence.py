"""Cross-site tracking in the same Crohn donors."""

from validation import *


def run():
    m, x = load("cell")
    sel = m[m.p.str.startswith("0e5c75") & (m.dx == "02.01") & (m.dn >= 20) & (m.depth >= 10000)]

    def pair(site, cl):
        h = sel[(sel.tissue == site) & (sel.cluster == cl)].copy()
        h["idx"] = h.index
        return h.set_index("donor", verify_integrity=True)

    idx = pair("blood", "Total").index
    for site in ["blood", "ileum"]:
        for cl in ["Total", "T", "MonoMac"]:
            idx = idx.intersection(pair(site, cl).index)
    ag = []
    rows = []
    jk = {}
    gene_table = []
    features = {r.name: r.genes.split("|") for r in f.itertuples() if r.theme != "Sex linked"}
    features.update({U: G[U]})
    for cl in ["Total", "T", "MonoMac"]:
        ps = {}
        meta = {}
        for site in ["blood", "ileum"]:
            h = pair(site, cl).loc[idx]
            w = x.loc[h.idx].reset_index(drop=True)
            meta[site] = h
            w = w.loc[:, w.std().gt(0.000001) & (w.gt(0).sum() >= 10)]
            w = pd.DataFrame(z(w.to_numpy()), columns=w.columns)
            ps[site] = w
        cols = dict(Blood=ps["blood"], Ileum=ps["ileum"])
        G1 = set(ps["blood"]) & set(ps["ileum"])
        hb = meta["blood"]
        hl = meta["ileum"]
        D = np.column_stack(
            [
                np.ones(len(idx)),
                hl.age_num,
                hl.sex.eq("female"),
                hl.inflammation.eq("inflamed"),
                np.log(hb.depth),
                np.log(hl.depth),
                np.log(hb.dn),
                np.log(hl.dn),
            ]
        )
        assert np.array_equal(hb.sex, hl.sex) and np.allclose(hb.age_num, hl.age_num)
        kept = [
            (key, [g for g in gs if g in G1])
            for key, gs in features.items()
            if len(set(gs) & G1) >= 0.7 * len(gs)
        ]
        common = sorted(set(sum([x[1] for x in kept], [])))
        mp = pd.Index(common)
        W = np.column_stack([mp.isin(gs) / len(gs) for key, gs in kept])
        for name, gl in kept:
            gene_table.append(dict(feature=name, cluster=cl, n=len(gl), genes="|".join(gl)))
        if cl == "Total":
            total = ps
            TD = D
        A1 = ps["blood"][common].values
        B1 = ps["ileum"][common].values
        if cl != "Total":
            tot1 = total["blood"].reindex(columns=common, fill_value=0).values
            tot2 = total["ileum"].reindex(columns=common, fill_value=0).values
            assert common == sorted(set(common) & set(total["blood"]) & set(total["ileum"]))
        corr = []
        jkt = []
        for ii in range(-1, len(idx)):
            mask = np.arange(len(idx)) != ii
            a, b = [z(res(D[mask], z(v[mask]) @ W)) for v in [A1, B1]]
            corr.append((a * b).sum(0) / (len(a) - 1))
            if cl != "Total":
                a, b = [z(res(TD[mask], z(v[mask]) @ W)) for v in [tot1, tot2]]
                jkt.append((a * b).sum(0) / (len(a) - 1))
        jk[cl] = pd.DataFrame(corr, columns=[k for k, g0 in kept])
        if cl != "Total":
            jk[cl + "total"] = pd.DataFrame(jkt, columns=jk[cl].columns)
        for key, gs in features.items():
            k = [g for g in gs if g in G1]
            if len(k) < 0.7 * len(gs):
                continue
            A0 = np.column_stack([v[k].mean(1) for v in cols.values()])
            for adj, P in [("Raw", None), ("Adjusted", D)]:
                r = sumcorr(*A0.T, P)
                ag.append(dict(feature=key, cluster=cl, model=adj, n_gene=len(k), **r))
                w = z(res(P, A0) if P is not None else A0)
                rows.append(
                    pd.DataFrame(w, columns=list(cols)).assign(
                        feature=key, cluster=cl, model=adj, pair=np.arange(1, len(idx) + 1)
                    )
                )
    tab("tracking_genes", gene_table)
    out = tab("tracking", bh(pd.DataFrame(ag).sort_values("p")))
    tab("tracking_scores", pd.concat(rows, ignore_index=True))
    rows = []
    for cl in ["MonoMac", "T"]:
        common = jk[cl].columns
        j = jk[cl][common] - jk[cl + "total"][common]
        delta = j.iloc[0]
        se = j.iloc[1:].std() * (len(idx) - 1) / len(idx) ** 0.5
        margin = st.t.ppf(0.975, len(idx) - 1) * se
        pv = 2 * st.t.sf(np.abs(delta / se), len(idx) - 1)
        rows.append(
            pd.DataFrame(
                dict(
                    feature=common,
                    cluster=cl,
                    r=jk[cl].iloc[0],
                    total_r=jk[cl + "total"].iloc[0],
                    delta=delta,
                    se=se,
                    lo=delta - margin,
                    hi=delta + margin,
                    p=pv,
                )
            )
        )
    dd = tab("tracking_difference", bh(pd.concat(rows, ignore_index=True)).sort_values("p"))
    print(dd.head(5))
    print(out[out.model.eq("Adjusted")].head(10)[["feature", "cluster", "r", "p", "q"]].round(5))
    print(out[out.feature.eq(U)])


if __name__ == "__main__":
    run()
