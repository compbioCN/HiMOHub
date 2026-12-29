from common import *
from contrasts import scores
from score import sets

a = scores()
bdir = Path("../evaluation/bulk")
W = read(bdir / "weights.tsv")
r = read(bdir / "tests.tsv")
r = r[r.q_two.astype(float) < 0.05]
focus = [
    ("218acb_blood", "T", "T_IFN"),
    ("218acb_blood", "MonoMac", "M_IFN"),
    ("218acb_blood", "MonoMac", "M_IL6"),
    ("218acb_blood", "T", "T_cycle"),
    ("0e5c75_ileum", "Epithelial", "E_DUOX"),
    ("37a17b_cortex", "Microglia", "G_CCL3"),
    ("37a17b_cortex", "Astrocyte", "A_SOCS"),
]


def test(v):
    p, c, key = v
    x = eligible(a[(a.p == p) & (a.cluster == c)])
    X, G = mat(p)
    Y = X[x.id.values].toarray()
    pop = pd.DataFrame(dict(g=G, f=(Y > 0).mean(0), mu=normalize(Y).mean(0)))
    pop = pop[pop.f > 0].copy()
    rng = np.random.default_rng(35)
    out = []
    for id, k in r.groupby("train"):
        gg = set((bdir / "expr" / f"{id}.genes").read_text().splitlines())
        v = pop[pop.g.isin(gg)].copy()
        v["bin"] = pd.qcut(v.mu.rank(method="first"), 20, labels=False)
        n = v[v.g.isin(sets[key])].groupby("bin").size()
        for mod in k.itertuples():
            z = set(W[W.module == mod.module].gene)
            v["target"] = v.g.isin(z).astype(int)
            O = v[v.g.isin(sets[key]) & v.target.eq(1)]
            bg = v.groupby("bin").target.agg(["size", "sum"])
            null = np.zeros(10000)
            for j, l in n.items():
                t, g = bg.loc[j]
                null += rng.hypergeometric(g, t - g, l, 10000)
            out.append(
                [
                    p,
                    key,
                    mod.module,
                    mod.top_gene,
                    len(v),
                    n.sum(),
                    v.target.sum(),
                    len(O),
                    null.mean(),
                    (1 + (null >= len(O)).sum()) / 10001,
                    "|".join(sorted(O.g)),
                ]
            )
    return out


if __name__ == "__main__":
    with get_context("fork").Pool(7) as pool:
        res = sum(pool.map(test, focus), [])
    q = pd.DataFrame(
        res,
        columns="p signature module name universe program core overlap expected pval genes".split(),
    )
    q["q"] = fdr(q.pval)
    write(q, "bridges.tsv")
    mu = []
    for p, lin, key in (focus[0], focus[1], focus[4]):
        v = a[a.p.eq(p)]
        t = eligible(v[v.cluster.eq(lin)], 100).set_index("sid")
        tcase = gg(t)[0]
        for c, m in eligible(v[v.lineage.eq(lin) & v.cluster.ne(lin)]).groupby("cluster"):
            h = m[m.sid.isin(t.index)].copy()
            h["share"] = 100 * h.dn / h.sid.map(t.dn)
            spec = prep(h, tcase)
            if spec is None:
                continue
            b, D, _ = spec
            z = b[key].values
            mu.append(
                [
                    p,
                    c,
                    lin,
                    len(b),
                    *linear(D, b.share.values),
                    *linear(D, (z - z.mean()) / z.std()),
                ]
            )
    write(
        pd.DataFrame(mu, columns="p cluster lineage n change lo hi p1 beta low high p2".split()),
        "paired_endpoints.tsv",
    )
