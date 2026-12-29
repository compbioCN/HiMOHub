from common import *
from sklearn.model_selection import KFold
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
import warnings

warnings.filterwarnings("ignore", category=RuntimeWarning)


def scores():
    a = read("scores.tsv.gz")
    for k in (
        "dn dm n depth id age_num sid".split()
        + read("sets.tsv").key.tolist()
        + ["T_IFN_sum", "M_IFN_sum", "E_DUOX_sum"]
    ):
        if k in a:
            a[k] = pd.to_numeric(a[k], errors="coerce")
    return a


def shift(p):
    a = x[x.p == p]
    tot = a[a.cluster == "Total"].set_index("sid")
    co = []
    sens = []
    decomp = []
    cor = []
    cv = []
    rng = np.random.default_rng(592)
    for c, m in a.groupby("cluster"):
        if c == "Total":
            continue
        lin = m.lineage.iloc[0]
        parent = lin if "." in c else "Total"
        for dx in gg(tot):
            z = a[(a.cluster == parent) & (a.dn >= 100)].copy()
            pop = m.set_index("sid")
            z["count"] = z.sid.map(pop.dn).fillna(0)
            z["subD"] = z.sid.map(pop.depth).fillna(0)
            z["prop"] = z["count"] / z.dn
            z["allprop"] = z["count"] / z.n
            z["rna"] = z.subD / z.depth
            spec = prep(z, dx)
            if spec is not None:
                b, D, _ = spec
                if (b["count"] >= 5).sum() >= 5:
                    for k in ["prop", "allprop", "rna"]:
                        v = b[k].values * 100
                        co.append(
                            [
                                p,
                                c,
                                dx,
                                k,
                                len(b),
                                int(D.case.sum()),
                                v[D.case == 1].mean(),
                                v[D.case == 0].mean(),
                                *linear(D, v),
                            ]
                        )
            if lin not in ["T", "MonoMac", "Epithelial", "Microglia", "Astrocyte"]:
                continue
            k = {
                "T": "T_IFN",
                "MonoMac": "M_IFN",
                "Epithelial": "E_DUOX",
                "Microglia": "G_CCL3",
                "Astrocyte": "A_SOCS",
            }[lin]
            for dep, umi in [(10, 5000), (20, 10000), (50, 10000), (100, 10000), (20, 25000)]:
                spec = prep(eligible(m, dep, umi), dx)
                if spec is None:
                    continue
                b, D, _ = spec
                v = b[k].values
                if not np.isfinite(v).all() or v.std() == 0:
                    continue
                sens.append([p, c, dx, k, dep, umi, len(b), *linear(D, (v - v.mean()) / v.std())])
    for lin, key in [("T", "T_IFN"), ("MonoMac", "M_IFN"), ("Epithelial", "E_DUOX")]:
        t = eligible(a[a.cluster == lin], 100, 10000)
        sub = a[(a.lineage == lin) & a.cluster.ne(lin)]
        for dx in gg(t):
            spec = prep(t, dx)
            if spec is None:
                continue
            b, D, _ = spec
            if b[key + "_sum"].isna().any():
                continue
            v = (
                sub.pivot(index="sid", columns="cluster", values="depth")
                .reindex(b.sid)
                .fillna(0)
                .values
            )
            j = (
                sub.pivot(index="sid", columns="cluster", values=key + "_sum")
                .reindex(b.sid)
                .fillna(0)
                .values
            )
            assert np.allclose(j.sum(1), b[key + "_sum"]) and np.allclose(v.sum(1), b.depth)
            # donor-equal pooled rates per subtype, denominator shared per donor
            den = b.depth.to_numpy()[:, None]
            V = v / den
            J = 1e6 * j / den

            def means(sel):
                n = sel.sum()
                I = np.flatnonzero(sel)
                w = rng.multinomial(n, np.ones(n) / n, size=1000) / n
                w = np.vstack([np.ones(n) / n, w])
                return w @ V[I], w @ J[I]

            v1, j1 = means(D.case.values == 1)
            v0, j0 = means(D.case.values == 0)
            r1 = j1 / np.maximum(v1, 1e-14)
            r0 = j0 / np.maximum(v0, 1e-14)
            r1[v1 == 0] = r0[v1 == 0]
            r0[v0 == 0] = r1[v0 == 0]
            comp = ((v1 - v0) * (r1 + r0) / 2).sum(1)
            act = ((r1 - r0) * (v1 + v0) / 2).sum(1)
            total = (j1 - j0).sum(1)
            assert np.allclose(total, comp + act)
            for nm, res in [("Total", total), ("Mix", comp), ("State", act)]:
                decomp.append(
                    [p, dx, lin, key, len(b), nm, res[0], *np.percentile(res[1:], [2.5, 97.5])]
                )
    # Paired lineages within one donor, no shared genes. Adjusted correlation and interaction.
    t = eligible(a[a.cluster == "T"])
    m = eligible(a[a.cluster == "MonoMac"])
    tm = t.merge(
        m[["sid", "M_IFN", "M_only", "MP_MonoMac_01", "depth"]], on="sid", suffixes=("", "_m")
    )
    for dx in gg(tm):
        spec = prep(tm, dx)
        if spec is None:
            continue
        b, D, _ = spec
        for k, l, lab in [
            ("T_IFN", "M_IFN_m", "top30"),
            ("T_only", "M_only_m", "disjoint"),
            ("MP_T_01", "MP_MonoMac_01_m", "prior"),
        ]:
            Y = b[[k, l]].values
            if not np.isfinite(Y).all() or (Y.std(0) == 0).any():
                continue
            W = np.column_stack([D, np.log(b[["depth", "depth_m"]].values)])
            R = Y - W @ (np.linalg.pinv(W) @ Y)
            r = np.corrcoef(R.T)[0, 1]
            z = R / R.std(0)
            I = np.column_stack([D.intercept, z[:, 0] * D.case, z[:, 0], W[:, 1:]])
            if len(I) <= I.shape[1] + 1:
                continue
            per = rng.permutation(np.tile(np.arange(len(R)), (1, 1)))
            # Freedman-Lane with permutation of residuals within case/reference arms
            ix = np.tile(np.arange(len(b)), (1000, 1))
            for v in (0, 1):
                j = np.where(D.case.values == v)[0]
                ix[:, j] = j[np.argsort(rng.uniform(size=(1000, len(j))), axis=1)]
            H = R[:, 1][ix]
            H -= H @ W @ np.linalg.pinv(W)
            null = (H @ R[:, 0]) / (np.linalg.norm(R[:, 0]) * np.linalg.norm(H, axis=1) + 1e-10)
            cor.append(
                [
                    p,
                    dx,
                    lab,
                    len(b),
                    r,
                    (1 + (abs(null) >= abs(r)).sum()) / 1001,
                    *linear(I, z[:, 1]),
                ]
            )
            if lab == "disjoint":
                b["T_res"] = z[:, 0]
                b["M_res"] = z[:, 1]
                write(b[["sid", "dx", "T_res", "M_res"]], "viz/" + p + "__" + dx + "_res.tsv")
    # Cross-validated disjoint-gene reconstruction of aggregate blood or tissue RNA.
    for region, lin, k, target in [
        ("blood", "MonoMac", "M_IFN", "0102_Blood_06"),
        ("ileum", "Epithelial", "E_DUOX", "0202_Colon_07"),
        ("skin", "Epithelial", "E_DUOX", "0601_Skin_11"),
    ]:
        if tblock[p] != region:
            continue
        m = eligible(a[a.cluster == lin])
        specx = sets[k] - sets[target]
        if len(m) < 20 or len(specx) < 5:
            continue
        X, G = mat(p)
        sel = np.where(np.isin(G, list(specx)))[0]
        if len(sel) < 5:
            continue
        m = m.copy()
        m["score"] = np.log2(
            1 + X[m.id.values][:, sel].toarray() * 1e6 / (m.depth.values[:, None] + 1)
        ).mean(1)
        for dx in gg(m):
            spec = prep(m, dx)
            if spec is None:
                continue
            b, D, _ = spec
            y = b.sid.map(tot[target]).values
            if not np.isfinite(y).all():
                continue
            w = np.column_stack([D, np.log(b.n)])
            v = (b.dn / b.n).values
            fold = list(KFold(n_splits=5, shuffle=True, random_state=44).split(y))
            for nm, S in [
                ("Design", w),
                ("Mix", np.column_stack([w, v])),
                ("State", np.column_stack([w, v, b.score])),
            ]:
                pred = np.zeros(len(b))
                for tr, te in fold:
                    st = StandardScaler().fit(S[tr])
                    pred[te] = (
                        Ridge(alpha=5).fit(st.transform(S[tr]), y[tr]).predict(st.transform(S[te]))
                    )
                cv.append(
                    [
                        p,
                        dx,
                        lin,
                        k,
                        target,
                        len(b),
                        len(sel),
                        nm,
                        1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum(),
                        np.abs(y - pred).mean(),
                    ]
                )
                write(dict(sid=b.sid, y=y, pred=pred), "viz/" + p + "_" + nm + "_cv.tsv")
    return co, sens, decomp, cor, cv


if __name__ == "__main__":
    x = scores()
    tblock = x.groupby("p").region.first().to_dict()
    sets = {t.key: set(t.genes.split("|")) for t in read("sets.tsv").itertuples()}
    with get_context("fork").Pool(16) as pool:
        R = pool.map(shift, x.p.unique(), chunksize=1)
    for j, (name, cols) in enumerate(
        [
            ("abundance", "p cluster dx denominator n case mean1 mean0 beta lo hi pval"),
            ("sensitivity", "p cluster dx signature dn umi n beta lo hi pval"),
            ("decomposition", "p dx lineage signature n term beta lo hi"),
            ("coupling", "p dx type n r perm beta lo hi pval"),
            ("variance", "p dx lineage predictor target n disjoint model R2 MAE"),
        ]
    ):
        q = pd.DataFrame(sum([m[j] for m in R], []), columns=cols.split())
        if "pval" in q:
            q["q"] = fdr(q.pval.fillna(1))
        if "perm" in q:
            q["perm_q"] = fdr(q.perm.fillna(1))
        write(q, name + ".tsv")
        print(name, len(q))
