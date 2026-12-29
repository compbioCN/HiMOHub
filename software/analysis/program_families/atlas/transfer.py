"""Rebuild the PF004 gene set in the absence of disease-linked sources. Conditional gene resampling."""

from project import *
from scipy.spatial import cKDTree
from multiprocessing import get_context

groups = [
    ("218acb_blood", "01.02"),
    ("0e5c75_ileum", "02.01"),
    ("5e9d99_ileum", "02.01"),
    ("8e47ed_ileal_mucosa", "02.01"),
    ("a37f85_ileum_lamina_propria", "02.01"),
]


def contrast(task):
    k, p, dx, c, group = task
    rng = np.random.default_rng(k + 446)
    x = xx[(xx.p == p) & (xx.cluster == c) & (xx.dx.isin([dx, "Ref"]))].copy()
    if group != "all":
        if group == "local":
            x = x[(x.dx == dx) & x.inflammation.isin(["uninflamed", "inflamed"])].copy()
            x.loc[x.inflammation == "uninflamed", "dx"] = "Ref"
        else:
            x = x[(x.dx == "Ref") | (x.inflammation == group)]
    s = prep(x, dx)
    if s is None:
        return []
    b, D, _ = s
    X, G = mat(p)
    b = b.reset_index(drop=True)
    A = sp.diags(1e6 / (b.depth.values + 1)) @ X[b.id.to_numpy()]
    A = A.toarray()
    np.log2(1 + A, out=A)
    gs = sets0[dx]
    lab = np.flatnonzero(np.isin(G, gs))
    if len(lab) < 0.8 * len(gs):
        return []
    z = A[:, lab].mean(1)
    pred = stats.zscore(z)
    e, l, h, pv = linear(D, pred[:, None])
    dd = np.column_stack([D, np.log(b.depth), np.log(b.dn)])
    de, dl, dh, dp = linear(dd, pred[:, None])
    feat = np.column_stack([np.log1p(A.mean(0)), np.log1p(A.std(0)), (A > 0).mean(0)])
    feat = stats.zscore(feat, axis=0)
    pool = np.flatnonzero(~np.isin(G, gs) & (A.std(0) > 0))
    tree = cKDTree(feat[pool])
    candidates = pool[tree.query(feat[lab], k=150)[1]]
    pick = np.empty((5000, len(lab)), int)
    for j, ids in enumerate(candidates):
        sel = rng.choice(ids, len(pick))
        while True:
            dup = (pick[:, :j] == sel[:, None]).any(1)
            if not dup.any():
                break
            sel[dup] = rng.choice(ids, dup.sum())
        pick[:, j] = sel
    weights = sp.csr_matrix(
        (
            np.full(pick.size, 1 / len(lab)),
            (np.repeat(np.arange(len(pick)), len(lab)), pick.ravel()),
        ),
        shape=(len(pick), len(G)),
    )
    N = stats.zscore(weights @ A.T, axis=1)
    null = N @ np.linalg.pinv(dd)[1]
    assert np.all(np.isfinite(null))
    np.save("viz/null_%03d" % k, null)
    return [
        [
            k,
            p,
            c,
            dx,
            group,
            b.dx.eq(dx).sum(),
            b.dx.eq("Ref").sum(),
            len(lab),
            e[0],
            l[0],
            h[0],
            pv[0],
            de[0],
            dl[0],
            dh[0],
            dp[0],
            np.median(null),
            np.quantile(null, 0.025),
            np.quantile(null, 0.975),
            (1 + sum(abs(null) >= abs(de[0]))) / (len(null) + 1),
        ]
    ]


if __name__ == "__main__":
    xx = eligible(selected())
    sets0 = {
        r.excluded: r.list.split("|")
        for r in df("refit.tsv").query("family=='PF004' and split=='dx'").itertuples()
    }
    tasks = [
        (p, dx, c, k)
        for p, dx in groups
        for c in [
            "T",
            "T.05",
            "T.06",
            "MonoMac",
            "MonoMac.01",
            "MonoMac.06",
            "Epithelial",
            "Epithelial.10",
        ]
        for k in (["all"] if dx != "02.01" else ["all", "local", "uninflamed", "inflamed"])
    ]
    with get_context("fork").Pool(8) as pool:
        r = pool.map(contrast, [(i, *v) for i, v in enumerate(tasks)], chunksize=1)
    t = pd.DataFrame(
        sum(r, []),
        columns="id p cluster dx group case ref n_genes beta lo hi pval adj low high p_adj null_median null_lo null_hi p_random".split(),
    )
    t["q_adj"] = fdr(t.p_adj)
    t["q_random"] = fdr(t.p_random)
    write(t, "refit_test.tsv")
    print(
        t[["p", "cluster", "group", "case", "ref", "adj", "low", "high", "q_adj", "q_random"]]
        .round(3)
        .to_string(index=False)
    )
