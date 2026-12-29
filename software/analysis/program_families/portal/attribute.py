"""Partition measured aggregate RNA by donor and captured lineage. No imputation, every fraction recomposes."""

from base import *

sys.path.insert(0, str(D))
from common import mat, data
from multiprocessing import get_context
from scipy.stats import false_discovery_control as bh

GOI = "CXCL9 CXCL10 CXCL11 C1QA C1QB C1QC MZB1 CD79A MS4A1 IL1B CXCL5 DUOX2 DUOXA2 IFI27 IFIT3 IFIT1 ISG15 CXCL8 IL6 CCL20 STAT1 CD3D GZMK".split()


def project(rr):
    j, r = rr
    p = r.p
    gene_data = []
    subjects = []
    X, G = mat(p)
    gen = [s for s in GOI if s in G]
    ix = pd.Index(G).get_indexer(gen)
    b = read(D / "models" / (r.tag + ".donors"))
    sb = y[y.p == p]
    sn = sb[(sb.cluster == sb.lineage) & (sb.cluster != "Total") & sb.sid.isin(b.sid)]
    i = pd.Index(b.sid).get_indexer(sn.sid)
    l, levels = pd.factorize(sn.lineage, sort=True)
    V = np.zeros((len(b), len(levels), len(gen)))
    V[i, l, :] = X[sn.id.to_numpy()][:, ix].toarray()
    assert np.all(V.sum(1) == X[b.id.values][:, ix].toarray())
    counts = np.zeros(V.shape[:2])
    counts[i, l] = sn.depth
    depth = b.depth.values
    assert np.all(counts.sum(1) == depth)
    rng = np.random.default_rng(910 + j)

    def grp(mask):
        n = int(mask.sum())
        M = V[mask] / depth[mask, None, None] * 1e6
        W = np.vstack([np.full(n, 1 / n), rng.multinomial(n, np.ones(n) / n, 1000) / n])
        Z = (W @ M.reshape(n, -1)).reshape(-1, len(levels), len(gen))
        P = W @ (counts[mask] / depth[mask, None])
        return Z, P

    case = b.dx.eq(r.dx).values
    Z1, P1 = grp(case)
    Z0, P0 = grp(~case)
    diff = Z1 - Z0
    C0 = Z0 / np.maximum(P0[:, :, None], 1e-15)
    C1 = Z1 / np.maximum(P1[:, :, None], 1e-15)
    C1[P1 == 0] = C0[P1 == 0]
    C0[P0 == 0] = C1[P0 == 0]
    mix = (P1 - P0)[:, :, None] * (C1 + C0) / 2
    state = (C1 - C0) * (P1 + P0)[:, :, None] / 2
    assert np.allclose(diff, mix + state)

    def bound(v):
        return np.percentile(v[1:], [2.5, 97.5], axis=0)

    l0, h0 = bound(diff)
    ls, hs = bound(state)
    lm, hm = bound(mix)
    tot = diff.sum(1)
    lt, ht = bound(tot)
    for gi, g in enumerate(gen):
        nn1 = (V[case, :, gi] > 0).sum(0)
        nn0 = (V[~case, :, gi] > 0).sum(0)
        if not nn1.sum() + nn0.sum():
            continue
        for k, lin in enumerate(levels):
            if not nn1[k] + nn0[k]:
                continue
            gene_data.append(
                (
                    p,
                    r.dx,
                    r.project,
                    r.tissue,
                    g,
                    lin,
                    r.case,
                    r.ref,
                    nn1[k],
                    nn0[k],
                    Z1[0, k, gi],
                    Z0[0, k, gi],
                    diff[0, k, gi],
                    l0[k, gi],
                    h0[k, gi],
                    mix[0, k, gi],
                    lm[k, gi],
                    hm[k, gi],
                    state[0, k, gi],
                    ls[k, gi],
                    hs[k, gi],
                    tot[0, gi],
                    lt[gi],
                    ht[gi],
                )
            )
        if g in ("CXCL9", "CXCL10", "CXCL11", "MZB1") and p in [
            "0e5c75_ileum",
            "9fcb0b_gingiva",
            "5e9d99_ileum",
        ]:
            for t in range(len(b)):
                for k, lin in enumerate(levels):
                    subjects.append(
                        (
                            p,
                            r.dx,
                            g,
                            lin,
                            b.sid.iloc[t],
                            int(case[t]),
                            counts[t, k],
                            int(V[t, k, gi]),
                            depth[t],
                            1e6 * V[t, k, gi] / depth[t],
                        )
                    )
    return gene_data, subjects


if __name__ == "__main__":
    y = read(D / "units.tsv.gz")
    x = read(R / "models.tsv")
    with get_context("fork").Pool(12) as pool:
        t = pool.map(
            project,
            list(
                enumerate(
                    [
                        __import__("types").SimpleNamespace(**row)
                        for row in x[x.cluster == "Total"].to_dict("records")
                    ]
                )
            ),
        )
    a = pd.DataFrame(
        sum([z[0] for z in t], []),
        columns="p dx project tissue gene lineage cases ref detected_case detected_ref case_cpm ref_cpm effect lo hi mix mix_lo mix_hi state state_lo state_hi total total_lo total_hi".split(),
    )
    write(a, "contribution.tsv")
    write(
        pd.DataFrame(
            sum([z[1] for z in t], []),
            columns="p dx gene lineage sid case captured gene_counts depth cpm".split(),
        ),
        "plot_donor.tsv.gz",
    )
    print(
        a[a.gene.eq("CXCL9")]
        .sort_values("effect", ascending=False)[
            ["p", "lineage", "effect", "lo", "hi", "total", "total_lo", "total_hi"]
        ]
        .round(3)
        .head(14)
        .to_string(index=False)
    )
