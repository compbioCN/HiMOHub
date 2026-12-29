"""Stress test dependence on reused control donors. Rank 5 only, de novo HVG selection each split."""

from discover import *
from transfer import G, P


def fitpart(r, m, g, x, lib, ii, key):
    _, s, V = mat(r, [m[i] for i in ii], g, x[ii], lib[ii])
    rng = np.random.default_rng(seed(key))
    H, v = align([hals(V, 5, rng)[0] for i in range(5)])
    return [set(s[np.argsort(-h)[:30]]) for h in H], v


def one_test(l):
    r, m, g, x, lib = next(z for z in get("CD_ibdverse") if z[0]["lineage"] == l)
    ids = [i for i in G if P[i]["lineage"] == l and i.startswith("IM_")]
    rows = []
    a = np.array([i for i, z in enumerate(m) if z["arm"] == "control"])
    b = [i for i, z in enumerate(m) if z["arm"] == "case"]
    for it in range(20):
        rng = np.random.default_rng(seed(l + str(it)))
        v, w = np.array_split(rng.permutation(a), 2)
        # central question: find an analogous high-loading set in each disjoint subset.
        ix = np.r_[w, b]
        assert not set(ix) & set(v)
        ref, rs = fitpart(r, m, g, x, lib, v, "R" + l + str(it))
        mix, ms = fitpart(r, m, g, x, lib, ix, "M" + l + str(it))
        sim = np.array([[len(u & c) for c in ref] for u in mix])
        p, q = linear_sum_assignment(-sim)
        assert list(p) == list(range(5))
        link = np.array([[len(set(G[k]) & c) for c in mix] for k in ids])
        for h, i in zip(*linear_sum_assignment(-link)):
            key = ids[h]
            j = q[i]
            anchor = link[h, i] >= 8 and ms[i] >= 0.85
            rows.append(
                dict(
                    program=key,
                    split=it + 1,
                    reference_n=len(v),
                    pooled_n=len(ix),
                    label_overlap=link[h, i],
                    mutual_overlap=sim[i, j],
                    ref_stability=rs[j],
                    mixed_stability=ms[i],
                    recovered=int(anchor),
                    supported=int(anchor and sim[i, j] >= 8 and rs[j] >= 0.85),
                    shared_genes="|".join(sorted(mix[i] & ref[j])),
                )
            )
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        rows = sum(pool.map(one_test, LINS), [])
    save("atlas/disjoint_runs.tsv", rows)
    out = []
    for (prog,), a in group(rows, "program").items():
        n = sum(z["recovered"] for z in a)
        m = sum(z["supported"] for z in a)
        out.append(
            dict(
                program=prog,
                repeats=len(a),
                recovered=n,
                matched=m,
                overlap_median=np.median([z["mutual_overlap"] for z in a]),
                repeat_70pct=int(m >= 14),
            )
        )
    save("atlas/disjoint.tsv", out)
