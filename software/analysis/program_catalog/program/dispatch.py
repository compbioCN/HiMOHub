from helpers import *
import os, sys

sys.path.insert(0, str(here9))
import common as ss
from recur import go
from scipy.stats import norm
import itertools

gsets = {
    row.family: row.genes.split("|")
    for row in read("families.tsv").itertuples()
    if row.family in ["PF001", "PF004", "PF006", "PF011", "PF014", "PF016", "PF030"]
}
gs0 = {row.key: row.genes.split("|") for row in read("sets.tsv", here9).iloc[:10].itertuples()}
gs = {
    **gsets,
    **gs0,
    "C1Q": ["C1QA", "C1QB", "C1QC"],
    "lipid": "APOE LPL GPNMB TREM2 LIPA CTSB NPC2 ABCA1 CD9 CST7 SOAT1 PLIN2 SPP1 LGALS3".split(),
}
core = ["PF004", "PF011", "PF014", "PF016"]
for k in core:
    gs[k + "_only"] = [g for g in gs[k] if g != "UTY" and sum(g in gs[j] for j in core) == 1]
    genes = list(dict.fromkeys(itertools.chain.from_iterable(gs.values())))


def decomp(w, s, total, case):
    def group(i):
        w0 = np.broadcast_to(w[i], s[i].shape)
        x = s[i]
        r = total[i]
        return np.stack(
            [
                r.mean(0),
                w0.mean(0),
                x.mean(0),
                (w0 * x).mean(0),
                (w0 * x).mean(0) - w0.mean(0) * x.mean(0),
            ]
        )

    t1, w1, s1, l1, c1 = group(case)
    t0, w0, s0, l0, c0 = group(~case)
    share = (w1 - w0) * (s1 + s0) / 2
    state = (s1 - s0) * (w1 + w0) / 2
    assert np.allclose(share + state + c1 - c0, l1 - l0, atol=1e-6)
    return np.column_stack(
        [t1 - t0, share, state, c1 - c0, t1 - t0 - l1 + l0, l1 - l0, w1, w0, s1, s0]
    )


def split(z, coef):
    # symmetric exact decomposition with analytical donor influence SE, all unbiased contrasts are descriptive unadjusted means
    w = z.w.to_numpy()[:, None]
    s = coef[:, 0]
    r = coef[:, 1]
    case = z.dx.ne("Ref").values
    b = decomp(w, s, r, case)
    # Influence contributions to total, share, state, covariance and rest
    va = 0
    for j in [True, False]:
        i = case == j
        k = ~i
        ww = w[i] - w[i].mean(0)
        ss = s[i] - s[i].mean(0)
        wt = w[i] * s[i] - (w[i] * s[i]).mean(0)
        tot = r[i] - r[i].mean(0)
        share = ww * (s[i].mean(0) + s[k].mean(0)) * 0.5 + ss * (w[i].mean(0) - w[k].mean(0)) * 0.5
        state = ss * (w[i].mean(0) + w[k].mean(0)) * 0.5 + ww * (s[i].mean(0) - s[k].mean(0)) * 0.5
        covar = wt - ww * s[i].mean(0) - ss * w[i].mean(0)
        assert np.allclose(share + state + covar, wt, atol=1e-6)
        va += np.stack([tot, share, state, covar, tot - wt, wt], axis=-1).var(axis=0, ddof=1) / sum(
            i
        )
    se = np.sqrt(va)
    return b[:, :6], se, b[:, 6:]


def collect(p):
    x = data[data.p == p].copy()
    X, G = ss.mat(p)
    gi = pd.Index(G).get_indexer(genes)
    ok = gi >= 0
    idx = np.where(ok)[0]
    G = np.array(genes)[ok]
    fns = []
    mat = []
    for k, v in gs.items():
        mask = np.isin(G, v)
        if sum(mask) >= 0.8 * len(v):
            fns.append(k)
            mat.append(mask)
    mat = np.array(mat, float)
    fns = np.array(fns)
    X = X[:, gi[ok]].toarray()
    D = X * 1e6 / x.sort_values("id").depth.to_numpy()[:, None]
    S = np.log2(1 + D) @ mat.T / mat.sum(axis=1)
    z = x[x.cluster == "Total"][["sid", "depth", "id"]].rename(
        columns={"id": "tid", "depth": "tdepth"}
    )
    store = []
    ex = []
    don = []
    singles = []
    for c, y in ss.eligible(x).groupby("cluster"):
        if c == "Total":
            continue
        for dx in ss.gg(y):
            spec = ss.prep(y, dx)
            if spec is None:
                continue
            a, B, _ = spec
            n = len(a)
            a = a.merge(z, on="sid")
            a["w"] = a.depth / a.tdepth
            assert np.all(a.w <= 1.0001)
            block = a.block.iloc[0]
            case = int(B.case.sum())
            if (
                c
                in [
                    "T",
                    "MonoMac",
                    "B",
                    "Endothelial",
                    "Epithelial",
                    "Microglia",
                    "Plasma",
                    "Astrocyte",
                    "Fibroblast",
                ]
                and min(case, n - case) >= 8
            ):
                Z = np.stack([D[a.id.values], D[a.tid.values]], axis=1)
                # mean CPM per gene in program and individual marker
                select = [
                    "PF004",
                    "PF011",
                    "PF014",
                    "PF016",
                    "PF006",
                    "PF030",
                    "C1Q",
                    "E_DUOX",
                    "lipid",
                    "T_IFN",
                    "M_IFN",
                ]
                Zm = Z @ mat.T / mat.sum(axis=1)
                sel = np.isin(fns, select)
                F = np.r_[fns[sel], G]
                estimate, se, aux = split(a, np.concatenate([Zm[:, :, sel], Z], axis=2))
                for j, term in enumerate(["total", "mix", "state", "cov", "rest", "lineage"]):
                    v = estimate[:, j]
                    s = se[:, j]
                    ex.append(
                        pd.DataFrame(
                            dict(
                                p=p,
                                block=block,
                                cluster=c,
                                dx=dx,
                                n=n,
                                case=case,
                                program=F,
                                term=term,
                                beta=v,
                                se=s,
                                pval=2 * norm.sf(np.abs(v) / np.maximum(s, 1e-10)),
                                lo=v - s * 1.96,
                                hi=v + s * 1.96,
                                w1=aux[:, 0],
                                w0=aux[:, 1],
                                s1=aux[:, 2],
                                s0=aux[:, 3],
                            )
                        )
                    )
            if c in [
                "T",
                "MonoMac",
                "B",
                "Epithelial",
                "Microglia",
                "T.02",
                "MonoMac.05",
                "MonoMac.06",
                "Epithelial.10",
            ]:
                Y = S[a.id.values]
                dv = a[["p", "dx", "sid", "cluster", "w", "depth", "dn"]].reset_index(drop=True)
                dv["contrast"] = dx
                don.append(pd.concat([dv, pd.DataFrame(Y, columns=fns)], axis=1))
            h = B.copy()
            for name in ["depth", "dn"]:
                h[name] = np.log(a[name].values)
                if np.linalg.matrix_rank(h.to_numpy()) < len(h.columns):
                    h = h.drop(columns=name)
            if n - len(h.columns) < 5:
                continue
            if np.max((np.linalg.pinv(h).T * h.to_numpy()).sum(1)) > 0.99999:
                continue
            A = np.c_[S[a.id], np.log2(1 + D[a.id])]
            A = (A - A.mean(0)) / np.maximum(1e-8, A.std(0))
            names = np.r_[fns, G]
            e, l, r, pv = ss.linear(h, A)
            t = pd.DataFrame(
                dict(
                    p=p,
                    block=block,
                    cluster=c,
                    dx=dx,
                    n=n,
                    case=case,
                    program=names,
                    beta=e,
                    lo=l,
                    hi=r,
                    pval=pv,
                )
            )
            store.append(t[t.program.isin(fns)])
            singles.append(t[t.program.isin(G)])
    return store, singles, ex, don


if __name__ == "__main__":
    os.chdir(here9)
    data = ss.data()
    with ss.get_context("fork").Pool(4) as pool:
        out = pool.map(collect, data.p.unique())
    for j, k in enumerate(["adjusted", "singles", "components", "donors"]):
        z = pd.concat(sum([v[j] for v in out], []), ignore_index=True)
        if j < 3:
            z["q"] = bh(z.pval)
        if j == 0:
            r = go(z, ["program", "cluster"])
            print(r.query("q<.05")[["program", "cluster", "q"]].to_string(index=False))
            put(r, "adjusted_pc")
        if j == 1:
            d = z.query('cluster in ["T","B","MonoMac","MonoMac.05","MonoMac.06"]').copy()
            r = go(d, ["program", "cluster"])
            print(r.query("q<.05")[["program", "cluster", "q"]].head(30).to_string(index=False))
            put(r, "gene_pc")
        if j in [1, 2]:
            z.to_csv(here / (k + ".tsv.gz"), sep="\t", index=False, float_format="%.10g")
        else:
            put(z, k)
