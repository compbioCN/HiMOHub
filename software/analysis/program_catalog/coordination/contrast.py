"""Paired contrast of within-arm vs cross-arm alignment in the same donors."""

from core import *


def run():
    estimates = []
    comparisons = []
    levels = []
    for r, K, a in triples():
        obs = [Z[b.index] for b in a]
        pieces = [score(A, li[j::2]) for A in obs for li in [ieg, cyt] for j in range(2)]
        comp = [score(A, li) for li in [stress, G["PF004"]] for A in obs]
        if any(v is None for v in pieces + comp):
            continue
        if any(score(A, li) is None for A in obs for li in part["PF001"]):
            continue
        for adj in ["Clinical and depth", "Stress and IFN"]:
            k = (
                K
                if adj.startswith("Clinical")
                else np.c_[K, rankdata(np.column_stack(comp), axis=0)]
            )
            df = len(K) - np.linalg.matrix_rank(k) - 1
            if df < 10:
                continue
            note = r | dict(df=df, covariates=adj)
            w = res(k, np.column_stack(pieces)).reshape(len(k), 3, 4)
            for l, h in itertools.combinations(range(3), 2):
                M = w[:, l].T @ w[:, h]
                same = (M[0, 1] + M[1, 0] + M[2, 3] + M[3, 2]) / 4
                cross = (M[0:2, 2:4].sum() + M[2:4, 0:2].sum()) / 8
                estimates.append(
                    dict(
                        **note, left=tr[l], right=tr[h], same=same, cross=cross, delta=same - cross
                    )
                )
    save(pd.DataFrame(estimates), "arm_contrast_edges")
    d = independent("arm_contrast_edges", ["left", "right", "covariates"])
    q = (
        d.groupby(["source", "n", "project", "tissue", "covariates"])[["same", "cross", "delta"]]
        .mean()
        .reset_index()
    )
    save(q, "arm_contrast_sources")
    for name, u in q.groupby("covariates"):
        y = u.delta.values
        se = y.std(ddof=1) / np.sqrt(len(y))
        m = y.mean()
        h = t.ppf(0.975, len(y) - 1) * se
        comparisons.append(
            dict(
                covariates=name,
                n=u.n.sum(),
                sources=len(u),
                same=u.same.mean(),
                cross=u.cross.mean(),
                delta=m,
                lo=m - h,
                hi=m + h,
                pval=2 * t.sf(abs(m) / se, len(y) - 1),
            )
        )
    f = bh(pd.DataFrame(comparisons))
    print(f.to_string(index=False))
    save(f, "arm_contrast")
    gene = independent("gene_levels", ["cell", "gene"])
    a = gene.groupby(["gene", "cell"])["mean"].mean().unstack()
    save(a.reset_index(), "balanced_gene_mean")


if __name__ == "__main__":
    run()
