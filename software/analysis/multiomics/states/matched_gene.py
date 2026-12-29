"""Paired comparisons of a gene with the remaining members of the same program."""

from additional import *


def compare():
    sel = M[M.p.str.startswith("0e5c75") & (M.dx == "02.01") & (M.dn >= 20) & (M.depth >= 10000)]

    def idx(site, k):
        s = sel[(sel.tissue == site) & (sel.cluster == k)].copy()
        s["idx"] = s.index
        return s.set_index("donor", verify_integrity=True)

    c = ["Total", "MonoMac", "T"]
    sites = ["blood", "ileum"]
    ids = idx("blood", "Total").index
    for site in sites:
        for cl in c:
            ids = ids.intersection(idx(site, cl).index)
    assert len(ids) == 64
    meta = {k: [idx(site, k).loc[ids] for site in sites] for k in c}
    Y = {k: [X.loc[s.idx].reset_index(drop=True) for s in rows] for k, rows in meta.items()}

    def design(k):
        blood, gut = meta[k]
        return np.column_stack(
            [
                np.ones(len(ids)),
                gut.age_num,
                gut.sex.eq("female"),
                gut.inflammation.eq("inflamed"),
                np.log(blood.depth),
                np.log(gut.depth),
                np.log(blood.dn),
                np.log(gut.dn),
            ]
        )

    genes = (
        pd.read_table("tracking_genes.tsv")
        .query('cluster=="MonoMac" and feature.str.startswith("IL1R2")')
        .iloc[0]
        .genes.split("|")
    )
    rows = []
    pts = []
    for k in ["MonoMac", "Total"]:
        blood, ileum = Y[k]
        D = design(k)
        n = len(ids)
        r = []
        for ii in range(-1, n):
            ix = np.arange(n) != ii
            x, y = [z(h[genes].to_numpy()[ix]) for h in [blood, ileum]]
            l, r1 = [z(res(D[ix], a)) for a in [x, y]]
            one = (l * r1).sum(0) / (ix.sum() - 1)
            l, r1 = [z(res(D[ix], a.sum(1, keepdims=True) - a)) for a in [x, y]]
            rest = (l * r1).sum(0) / (ix.sum() - 1)
            r.append((one, rest))
        r = np.array(r)
        d = r[:, 1] - r[:, 0]
        se = d[1:].std(0, ddof=1) * (n - 1) / np.sqrt(n)
        ci = st.t.ppf(0.975, n - 1) * se
        pv = 2 * st.t.sf(np.abs(d[0] / se), n - 1)
        rows.append(
            pd.DataFrame(
                dict(
                    subset=k,
                    gene=genes,
                    n=n,
                    r_gene=r[0, 0],
                    r_others=r[0, 1],
                    delta=d[0],
                    se=se,
                    lo=d[0] - ci,
                    hi=d[0] + ci,
                    p=pv,
                )
            )
        )
        b, i = [z(res(D, z(h[genes].to_numpy()))) for h in [blood, ileum]]
        for j, gene in enumerate(genes):
            pts.append(
                pd.DataFrame(
                    dict(blood=b[:, j], ileum=i[:, j], gene=gene, subset=k, pair=np.arange(n) + 1)
                )
            )
    a = tab("gene_vs_rest", bh(pd.concat(rows)).sort_values("p"))
    print(a[a.gene.eq("IL1R2")].to_string(index=False))
    print(a[a.subset == "MonoMac"].r_others.agg(["min", "max"]))
    tab("gene_points", pd.concat(pts))


if __name__ == "__main__":
    compare()
