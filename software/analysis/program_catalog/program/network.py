"""Residual cross-lineage network on the named donor pseudobulk release."""

from dispatch import *
from itertools import combinations
from scipy.stats import t as student

f = read("families.tsv").query("blocks>=3 and sex_flag==False")
n = (
    read("membership.tsv")
    .groupby(["family", "lineage"])
    .block.nunique()
    .unstack(fill_value=0)
    .loc[f.family]
)
sig = {k: list(n.index[n[k] >= 2]) for k in n if (n[k] >= 2).any()}
mapping = f.set_index("family").lead.to_dict()
G = {r.family: r.genes.split("|") for r in f.itertuples()}
genes = sorted(set(sum(G.values(), [])))


def make_scores(lineages, G=G):
    l, r = lineages
    for a, b in itertools.product(sig[l], sig[r]):
        if a not in G or b not in G:
            continue
        if a == b:
            gl, gr = G[a][::2], G[b][1::2]
        else:
            gl, gr = sorted(set(G[a]) - set(G[b])), sorted(set(G[b]) - set(G[a]))
        assert not set(gl) & set(gr)
        if min(len(gl), len(gr)) >= 8:
            yield (l, r, a, b, gl, gr)


def inputs(y, l, r, dx):
    L = y[y.cluster == l]
    R = y[y.cluster == r]
    assert not L.sid.duplicated().any() and not R.sid.duplicated().any()
    t = L[L.sid.isin(R.sid)]
    v = ss.prep(t, dx)
    if v is None:
        return
    A, D, _ = v
    B = R.set_index("sid").loc[A.sid]
    assert (A.dx.values == B.dx.values).all() and not A.donor.duplicated().any()
    if min(D.case.sum(), len(D) - D.case.sum()) < 5:
        return
    for name, z in [("left", A), ("right", B)]:
        D[name + "_depth"] = np.log(z.depth.values)
        D[name + "_abundance"] = np.log(z.dn.values / z.n.values)
    return A, B, D


def residual(X, S):
    R = S - X @ (np.linalg.pinv(X) @ S)
    return R, len(X) - np.linalg.matrix_rank(X)


def test(R, df):
    Y, Z = np.split(R, 2, axis=1)
    u = np.sqrt((Y * Y).sum(0) * (Z * Z).sum(0))
    v = np.divide((Y * Z).sum(0), u, out=np.full_like(u, np.nan), where=u > 1e-8)
    return np.clip(v, -0.999999, 0.999999)


def run(p, sets=G, target=None):
    genes = sorted(set(sum(sets.values(), [])))
    y = ss.eligible(data[data.p == p])
    cl = sorted(set(y.groupby("cluster").size().loc[lambda z: z >= 14].index) & sig.keys())
    if len(cl) < 2:
        return []
    X, g = ss.mat(p)
    gi = pd.Index(g).get_indexer(genes)
    good = gi >= 0
    Z = np.log2(
        1
        + 1e6 * X[:, gi[good]].toarray() / data[data.p == p].sort_values("id").depth.values[:, None]
    )
    outs = []
    for l, r in combinations(cl, 2):
        tab = list(make_scores((l, r), sets))
        if not tab:
            continue
        F = np.array(genes)[good]
        weights = np.array([[np.isin(F, row[j]) for j in [4, 5]] for row in tab], float)
        ok = np.array(
            [
                min(weights[i, j].sum() / len(row[j + 4]) for j in [0, 1]) >= 0.8
                for i, row in enumerate(tab)
            ]
        )
        if not ok.any():
            continue
        res = pd.DataFrame([t[:4] for t in tab], columns=["left", "right", "fa", "fb"]).loc[ok]
        res["edge"] = res.left + "_" + res.fa + "__" + res.right + "_" + res.fb
        weights = weights[ok] / weights[ok].sum(axis=-1, keepdims=True)
        for dx in ss.gg(y):
            if target and dx != target:
                continue
            z = inputs(y, l, r, dx)
            if z is None:
                continue
            A, B, D = z
            C = D.case.values.astype(bool)
            S = np.c_[Z[A.id] @ weights[:, 0].T, Z[B.id] @ weights[:, 1].T]
            R, df0 = residual(D.values, S)
            if df0 < 10:
                continue
            corr = test(R, df0)
            v = res.assign(
                p=p,
                dx=dx,
                tissue=A.tissue.iloc[0],
                block=A.block.iloc[0],
                case=sum(C),
                ref=sum(~C),
                n=len(A),
                df0=df0 - 1,
                rho=corr,
                pval=2 * student.sf(abs(corr) * np.sqrt((df0 - 1) / (1 - corr * corr)), df0 - 1),
            )
            for name, idx in [("case", C), ("ref", ~C)]:
                h, deg = residual(D.values[idx], S[idx])
                v["df_" + name] = deg - 2
                v["r_" + name] = test(h, deg) if deg >= 10 else np.nan
            v["d_z"] = np.arctanh(v.r_case) - np.arctanh(v.r_ref)
            v["se_z"] = np.sqrt((1 / v.df_case + 1 / v.df_ref).where(v.d_z.notna()))
            v["p_d"] = 2 * norm.sf(abs(v.d_z / v.se_z))
            outs.append(v)
    return outs


def recurrent(y):
    vals = []
    for e, g in y.groupby("edge"):
        for mode in ["association", "rewiring"]:
            beta, pv = ("rho", "pval") if mode == "association" else ("d_z", "p_d")
            z = g.dropna(subset=[pv])
            m = len(z)
            if m < 2:
                continue
            two = z[pv].values
            ds = z[beta].values
            ps = []
            for sign in [1, -1]:
                ps.append(
                    min(1, np.sort(np.where(sign * ds > 0, two / 2, 1 - two / 2))[1] * (m - 1))
                )
            direction = 1 if ps[0] < ps[1] else -1
            yes = (direction * ds > 0) & (two < 0.05)
            vals.append(
                dict(
                    edge=e,
                    mode=mode,
                    m=m,
                    median=np.median(ds),
                    sign=direction,
                    pval=min(1, 2 * min(ps)),
                    hits=yes.sum(),
                    diseases=z.dx[yes].nunique(),
                    sites=z.tissue[yes].nunique(),
                    n=z.n.sum(),
                    min_loo=np.min(direction * (sum(ds) - ds) / (m - 1)),
                )
            )
    x = pd.DataFrame(vals)
    x["q"] = x.groupby("mode").pval.transform(bh)
    return x.sort_values("q")


if __name__ == "__main__":
    os.chdir(here9)
    data = ss.data()
    with ss.get_context("fork").Pool(4) as pool:
        out = pool.map(run, data.p.unique())
    x = (
        pd.concat(sum(out, []))
        .dropna(subset=["pval"])
        .sort_values(["n", "p", "dx"], ascending=[False, True, True])
    )
    put(x, "all_network")
    t = x.drop_duplicates(["edge", "block"]).copy()
    t["qval"] = bh(t.pval)
    t["q_d"] = bh(t.p_d)
    put(t, "network")
    pairs = recurrent(t)
    put(pairs, "replicated")
    put(
        pd.DataFrame(
            [
                (l + "_" + a + "__" + r + "_" + b, "|".join(gl), "|".join(gr))
                for l, r in combinations(sorted(sig), 2)
                for _, _, a, b, gl, gr in make_scores((l, r))
            ],
            columns=["edge", "genes_l", "genes_r"],
        ),
        "edge_genes",
    )
    print(t.shape, t.p_d.notna().sum())
    print(pairs.query("q<.05").groupby("mode").size())
    print(t.sort_values("q_d")[["edge", "p", "dx", "n", "r_case", "r_ref", "p_d", "q_d"]].head(10))
