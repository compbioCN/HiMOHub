"""Leave source weights and donor design intact and reallocate functional gene labels."""

from core import *


def run(n=9999):
    use = read(wd / "arm_contrast_sources.tsv").query('covariates=="Stress and IFN"')
    d = np.zeros(n + 1)
    pool = ieg + cyt
    random = np.random.default_rng(1187)
    random_order = np.vstack(
        [np.arange(len(pool))] + [random.permutation(len(pool)) for _ in range(n)]
    )
    M = np.eye(len(pool))[random_order].reshape(n + 1, len(pool), len(pool))
    b = len(ieg)
    allocations = np.stack(
        [M[:, 0:b:2].sum(1), M[:, 1:b:2].sum(1), M[:, b::2].sum(1), M[:, b + 1 :: 2].sum(1)], 1
    )
    for r, K, a in triples():
        if not ((use.project == r["project"]) & (use.tissue == r["tissue"])).any():
            continue
        obs = [Z[h.index] for h in a]
        comp = [score(A, li) for li in [stress, G["PF004"]] for A in obs]
        k = np.c_[K, rankdata(np.column_stack(comp), axis=0)]
        for j in range(0, len(d), 250):
            A = allocations[j : j + 250].reshape(-1, len(pool))
            idx = [genes.index(g) for g in pool]
            vals = [
                np.nan_to_num(y[:, idx]) @ A.T / np.maximum(1, np.isfinite(y[:, idx]) @ A.T)
                for y in obs
            ]
            W = [res(k, v).reshape(len(K), -1, 4) for v in vals]
            for l, h in itertools.combinations(range(3), 2):
                R = np.einsum("ndj,ndk->djk", W[l], W[h])
                same = (R[:, 0, 1] + R[:, 1, 0] + R[:, 2, 3] + R[:, 3, 2]) / 4
                cross = (R[:, 0:2, 2:4].sum((1, 2)) + R[:, 2:4, 0:2].sum((1, 2))) / 8
                d[j : j + 250] += (same - cross) / (3 * len(use))
    assert abs(d[0] - use.delta.mean()) < 0.00001 and np.isfinite(d).all()
    save(pd.DataFrame({"draw": range(n + 1), "delta": d}), "gene_null")
    e = pd.DataFrame(
        [
            dict(
                draws=n,
                observed=d[0],
                null_median=np.median(d[1:]),
                null_q95=np.quantile(d[1:], 0.95),
                p_upper=(d >= d[0]).sum() / (n + 1),
            )
        ]
    )
    save(e, "gene_null_test")
    print(e)


if __name__ == "__main__":
    run()
