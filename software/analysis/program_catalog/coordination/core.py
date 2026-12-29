"""Decompose the observed covariance into coupled functional components."""

from triad import *


def assoc():
    out = []
    arms0 = []
    coords = []
    for r, K, a in triples():
        obs = [Z[b.index] for b in a]
        check = [score(A, li) for A in obs for li in part["PF001"]]
        if any(v is None for v in check):
            continue
        for adj in ["Clinical and depth", "Stress and IFN"]:
            comp = [score(A, li) for li in [stress, G["PF004"]] for A in obs]
            if adj.startswith("Stress") and any(v is None for v in comp):
                continue
            k = (
                K
                if adj.startswith("Clinical")
                else np.c_[K, rankdata(np.column_stack(comp), axis=0)]
            )
            df = len(K) - np.linalg.matrix_rank(k) - 1
            if df < 10:
                continue
            note = r | dict(df=df, covariates=adj)
            for l, li in [("Early TF", ieg), ("Cytokine", cyt), ("Early response", G["PF001"])]:
                # Every estimate is based on disjoint gene sets across cell types.
                vals = [score(A, li[j::2]) for A in obs for j in range(2)]
                if any(v is None for v in vals):
                    continue
                W = res(k, np.column_stack(vals)).reshape(len(k), 3, 2)
                for j, h in itertools.combinations(range(3), 2):
                    R = W[:, j, :].T @ W[:, h, :]
                    arms0.append(
                        dict(**note, category=l, left=tr[j], right=tr[h], r=(R[0, 1] + R[1, 0]) / 2)
                    )
                if l == "Early response":
                    for z in W:
                        coords.append(
                            dict(
                                **note,
                                **{
                                    l + str(b + 1): z[j, b] * np.sqrt(len(K))
                                    for j, l in enumerate(tr)
                                    for b in range(2)
                                },
                            )
                        )
            # Each gene is tested against the OTHER lineage scores after removing that gene.
            for i, g in enumerate(G["PF001"]):
                vals = [score(A, [u for u in G["PF001"] if u != g]) for A in obs]
                if any(v is None for v in vals):
                    continue
                S = res(k, np.column_stack(vals))
                for j, A in enumerate(obs):
                    m = A[:, genes.index(g)]
                    if not np.isfinite(m).all() or np.max(m) < 1e-4 or (m > 0).mean() < 0.2:
                        continue
                    v = res(k, m)
                    others = np.delete(S, j, axis=1).mean(1)
                    others /= np.linalg.norm(others)
                    out.append(dict(**note, gene=g, lineage=tr[j], r=v @ others))
    save(pd.DataFrame(arms0), "components_source")
    save(pd.DataFrame(out), "genes_source")
    save(pd.DataFrame(coords), "residuals")


def pool(fname, keys, minsource=5):
    u = independent(fname, keys)
    rows = []
    for key, w in u.groupby(keys):
        if len(w) < minsource:
            continue
        j = meta(w.r.values, w.df.values)
        rows.append(
            dict(
                **dict(zip(keys, key)),
                sources=len(w),
                n=w.n.sum(),
                r=j[0],
                lo=j[1],
                hi=j[2],
                pval=j[3],
            )
        )
    return bh(pd.DataFrame(rows)).sort_values("q")


def run():
    assoc()
    g = pool("genes_source", ["covariates", "gene", "lineage"])
    save(g, "genes_pooled")
    print(g.query("q<.05").to_string(index=False))
    a = pool("components_source", ["covariates", "category", "left", "right"])
    save(a, "components")
    print(a.to_string(index=False))
    # Descriptive marginal average of the three disjoint-gene correlations.
    v = independent("triple_source", ["signature", "left", "right"])
    b = v.groupby(["signature", "name", "source", "project", "n", "df"]).mean_r.mean().reset_index()
    c = []
    for (key, name), w in b.groupby(["signature", "name"]):
        if len(w) < 5:
            continue
        # Equal-source one-sample t test on source-averaged correlations.
        y = w.mean_r.to_numpy()
        se = y.std(ddof=1) / np.sqrt(len(y))
        delta = t.ppf(0.975, len(y) - 1) * se
        c.append(
            dict(
                signature=key,
                name=name,
                sources=len(w),
                n=w.n.sum(),
                r=y.mean(),
                lo=y.mean() - delta,
                hi=y.mean() + delta,
                pval=2 * t.sf(abs(y.mean()) / se, len(y) - 1),
            )
        )
    z = bh(pd.DataFrame(c)).sort_values("q")
    save(z, "mean_coordination")
    print(z.head(7).to_string(index=False))


if __name__ == "__main__":
    run()
