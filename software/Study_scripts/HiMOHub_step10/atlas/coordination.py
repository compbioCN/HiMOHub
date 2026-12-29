from project import *
from scipy import stats
import itertools
from numpy.linalg import pinv, matrix_rank

rng = np.random.default_rng(968)
pairs = [
    ("T", "MonoMac", "T_IFN", "M_IFN"),
    ("MonoMac", "Fibroblast", "Myeloid_chem", "Stroma_chem"),
    ("MonoMac", "Epithelial", "Myeloid_chem", "E_DUOX"),
    ("Endothelial", "T", "Vascular", "T_IFN"),
    ("Endothelial", "MonoMac", "Vascular", "M_IFN"),
    ("B", "Plasma", "B_activation", "Plasma_secretory"),
    ("Microglia", "Astrocyte", "Glial_lipid", "Astro_reactive"),
    ("Microglia", "Endothelial", "Glial_lipid", "Barrier"),
    ("T", "MonoMac", "T_effector", "Myeloid_chem"),
]


def go(p):
    x = vv[vv.p == p].copy()
    X, G = mat(p)
    r = []
    don = []
    info = []
    for i, (l1, l2, k1, k2) in enumerate(pairs):
        vv1 = x[x.cluster == l1]
        vv2 = x[x.cluster == l2]
        share = set(fixed[k1]) & set(fixed[k2])
        g1 = [g for g in fixed[k1] if g not in share]
        g2 = [g for g in fixed[k2] if g not in share]
        if min(len(vv1), len(vv2)) < 8:
            continue
        a = vv1.merge(
            vv2[["sid", "id", "dn", "depth"]], on="sid", suffixes=["", "_b"], validate="1:1"
        )
        if len(a) < 10:
            continue
        a["u"] = calc(X, G, a, {k1: g1}).get(k1, np.nan)
        b = a.copy()
        b["id"] = b.id_b
        b["depth"] = b.depth_b
        a["v"] = calc(X, G, b, {k2: g2}).get(k2, np.nan)
        a = a.dropna(subset=["u", "v"])
        for dx in gg(a):
            spec = prep(a, dx)
            if spec is None:
                continue
            h, D, bt = spec
            design = np.column_stack(
                [
                    D,
                    np.log(h[["depth", "depth_b"]]),
                    np.log(h[["dn", "dn_b"]].values / h.n.values[:, None]),
                ]
            )
            k = matrix_rank(design)
            if len(h) - k < 8:
                continue
            z = h[["u", "v"]].to_numpy()
            H = pinv(design)
            res = z - design @ (H @ z)
            if min(res.std(0)) < 1e-6:
                continue
            res /= res.std(0)
            rho = np.corrcoef(res.T)[0, 1]
            dfree = len(h) - k - 1
            pv = 2 * stats.t.sf(abs(rho) * np.sqrt(dfree / max(1e-12, 1 - rho**2)), dfree)
            lo, hi = np.tanh(np.arctanh(rho) + np.array([-1.96, 1.96]) / np.sqrt(dfree - 1))
            ld = stats.spearmanr(res[:, 0], res[:, 1]).statistic
            iz = np.arange(len(h))
            omit = [np.corrcoef(res[iz != j].T)[0, 1] for j in iz]
            W = np.column_stack([np.ones(len(h)), res[:, 0] * D.case, res[:, 0], design[:, 1:]])
            es = linear(W, res[:, 1])
            r.append(
                [
                    p,
                    h.block.iloc[0],
                    dx,
                    i,
                    l1,
                    l2,
                    k1,
                    k2,
                    len(g1),
                    len(g2),
                    len(h),
                    int(D.case.sum()),
                    k,
                    rho,
                    lo,
                    hi,
                    pv,
                    ld,
                    min(omit),
                    max(omit),
                    *es,
                ]
            )
            don.append(
                pd.DataFrame(
                    dict(
                        p=p,
                        dx=dx,
                        pair=i,
                        sid=h.sid,
                        case=D.case,
                        raw1=z[:, 0],
                        raw2=z[:, 1],
                        res1=res[:, 0],
                        res2=res[:, 1],
                    )
                )
            )
    return r, don


if __name__ == "__main__":
    vv = eligible(selected())
    with get_context("fork").Pool(12) as pool:
        out = pool.map(go, vv.p.unique(), chunksize=1)
    q = pd.DataFrame(
        sum([z[0] for z in out], []),
        columns="p block dx pair lineage1 lineage2 sig1 sig2 genes1 genes2 n cases rank r lo hi pval spearman leave_min leave_max int_beta int_lo int_hi int_p".split(),
    )
    q["q"] = fdr(q.pval)
    q["int_q"] = fdr(q.int_p)
    write(q, "coupled.tsv")
    write(pd.concat(sum([z[1] for z in out], [])), "coupled_donors.tsv")
    print(q.groupby("pair").agg({"p": "size", "block": "nunique", "r": "median", "q": "min"}))
    print(q.nsmallest(6, "q")[["p", "pair", "r", "n", "q"]])
