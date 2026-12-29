from common import *

F = read("factors.tsv")
F["name"] = F.p + "__" + F.cluster + "__" + F.j
F["lineage"] = F.cluster.str.split(".").str[0]


def signature(q, c, j):
    return F.loc[(F.p == q) & (F.cluster == c) & (F.j == str(j)), "members"].item().split("|")


st = signature("218acb_blood", "T", 8)
sm = signature("218acb_blood", "MonoMac", 3)
sets = {
    "T_IFN": st,
    "M_IFN": sm,
    "M_IL6": signature("218acb_blood", "MonoMac", 5),
    "T_cycle": signature("218acb_blood", "T", 1),
    "E_DUOX": signature("0e5c75_ileum", "Epithelial", 5),
    "G_CCL3": signature("37a17b_cortex", "Microglia", 2),
    "A_SOCS": signature("37a17b_cortex", "Astrocyte", 2),
}
sets.update(
    T_only=[g for g in st if g not in sm],
    M_only=[g for g in sm if g not in st],
    shared=[g for g in st if g in sm],
)
for n, v in list(sets.items())[:7]:
    sets[n + "_trim"] = v[5:]
    sets[n + "_top"] = v[:1]
for r in read(src.parent / "cohort_inventory/atlas/programs.tsv").itertuples():
    if r.program in ["MP_T_01", "MP_MonoMac_01"]:
        sets[r.program] = r.top30.split("|")
for key, v in read("../evaluation/bulk/weights.tsv").groupby("module"):
    if key in ["0601_Skin_11", "0601_Skin_02", "0202_Colon_07", "0102_Blood_06"]:
        sets[key] = v.gene.tolist()


def project(p):
    X, G = mat(p)
    a = x[x.p == p].sort_values("id").copy()
    assert np.array_equal(a.id, np.arange(len(a)))
    m = pd.Index(G)
    for key, v in sets.items():
        loc = m.get_indexer(v)
        loc = loc[loc >= 0]
        if len(loc) < len(v) * 0.8:
            continue
        A = X[:, loc].toarray()
        D = a.depth.values[:, None] + 1
        a[key] = np.log2(1 + 1e6 * A / D).mean(1)
        if key in ["M_IFN", "T_IFN", "E_DUOX"]:
            a[key + "_sum"] = A.sum(1)
    out = []
    e = []
    for c, y in eligible(a).groupby("cluster"):
        for dx in gg(y):
            spec = prep(y, dx)
            if spec is None:
                continue
            b, D, batch = spec
            names = [n for n in sets if n in b and b[n].std() > 1e-6]
            Y = b[names].to_numpy()
            Z = (Y - Y.mean(0)) / Y.std(0)
            effect, lo, hi, pval = linear(D, Z)
            out.extend(
                [p, c, dx, len(b), int(D.case.sum()), k, ep, l, h, pv]
                for k, ep, l, h, pv in zip(names, effect, lo, hi, pval)
            )
            if c == "Total":
                continue
            # Score all factors learned in a given cell class against other data in that class.
            pcol = "lineage" if "." not in c else "cluster"
            nf = F[F.cluster.eq(c)]
            if not len(nf):
                continue
            gs = [q.split("|") for q in nf.members]
            idx = m.get_indexer(np.array(gs).ravel()).reshape(-1, 30)
            ok = (idx >= 0).sum(1) >= 24
            if not ok.any():
                continue
            pos = np.unique(idx[ok][idx[ok] >= 0])
            expr = np.log2(
                1 + 1e6 * X[b.id.to_numpy()][:, pos].toarray() / (b.depth.to_numpy()[:, None] + 1)
            )
            W = (idx[ok] >= 0) * np.ones((sum(ok), 30))
            W /= W.sum(1, keepdims=True)
            Y = (expr[:, np.searchsorted(pos, idx[ok])] * W[None]).sum(2)
            effect, lo, hi, pval = linear(D, (Y - Y.mean(0)) / (Y.std(0) + 1e-12))
            e.extend(
                [p, c, dx, len(b), k, ep, l, h, pv]
                for k, ep, l, h, pv in zip(nf.name[ok], effect, lo, hi, pval)
            )
    return a, out, e


def match():
    m = []
    for c, z in F.groupby("cluster"):
        for r in z.itertuples():
            a = set(r.members.split("|"))
            for q, y in z.groupby("p"):
                if q == r.p:
                    continue
                j = np.argmax([len(a.intersection(v.split("|"))) for v in y.members])
                v = y.iloc[j]
                g = sorted(a.intersection(v.members.split("|")))
                m.append([r.name, r.p, c, q, v["name"], len(g), "|".join(g)])
    write(pd.DataFrame(m, columns="name p cluster test hit overlap genes".split()), "matches.tsv")


if __name__ == "__main__":
    x = data()
    write(
        pd.DataFrame(
            [(k, "|".join(v), len(v)) for k, v in sets.items()], columns=["key", "genes", "n"]
        ),
        "sets.tsv",
    )
    with get_context("fork").Pool(14) as pool:
        V = pool.map(project, x.p.unique(), chunksize=1)
    write(pd.concat([o[0] for o in V], ignore_index=True), "scores.tsv.gz")
    for j, fn in [(1, "effects.tsv"), (2, "transfers.tsv")]:
        b = pd.DataFrame(
            sum([o[j] for o in V], []),
            columns=(
                "p cluster dx n " + ("cases " if j == 1 else "") + "signature beta lo hi pval"
            ).split(),
        )
        b["q"] = fdr(b.pval)
        write(b, fn)
    match()
