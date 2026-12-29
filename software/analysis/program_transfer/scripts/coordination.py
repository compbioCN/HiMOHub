from transfer import *
from scipy.stats import norm


def pc(a, value, key):
    # within block Bonferroni for one-sided tests, second ordered p across blocks
    x = group(a, "organ")
    tested = len(x)

    def directional(sign):
        ps = []
        for v in x.values():
            z = min(
                float(b[key]) / 2 if float(b[value]) * sign > 0 else 1 - float(b[key]) / 2
                for b in v
            )
            ps.append(min(1, len(v) * z))
        return min(1, sorted(ps)[1] * (tested - 1)) if tested >= 2 else 1.0

    hi, lo = directional(1), directional(-1)
    return ("up" if hi < lo else "down" if hi > lo else "none"), min(1, 2 * min(hi, lo))


def synthesis():
    rows = list(read("atlas/effects.tsv"))
    out = []
    for k in G:
        a = [z for z in rows if z["program"] == k and z["scope"] == "external"]
        assert len({z["disease_id"] for z in a}) == len(a) and all(
            P[k]["train_job"] != z["contrast"] for z in a
        )
        direction, p = pc(a, "beta", "p")
        support = [
            x
            for x in a
            if float(x["p"]) < 0.05 and float(x["beta"]) * (1 if direction == "up" else -1) > 0
        ]
        r = dict(
            program=k,
            n=len(a),
            n_organs=len(group(a, "organ")),
            direction=direction,
            p=p,
            support="|".join(z["contrast"] for z in support),
            complete_sensitivity=int(
                all(
                    all(
                        float(z[u]) * float(z["beta"]) > 0
                        for u in (
                            "gene_min",
                            "gene_max",
                            "loo_min",
                            "loo_max",
                            "log_beta",
                            "no_legacy_beta",
                            "adj_beta",
                            "fixed_beta",
                        )
                        if z[u] != ""
                    )
                    and z["adj_beta"] != ""
                    for z in support
                )
                and len(support) > 1
            ),
        )
        for key, y, pv, fn in [
            ("adj", "adj_beta", "adj_p", lambda x: x["adj_p"] != ""),
            ("novel", "no_legacy_beta", "no_legacy_p", lambda x: True),
            ("healthy", "beta", "p", lambda x: x["reference_class"] == "explicit_healthy"),
            ("holdout", "beta", "p", lambda x: x["contrast"] not in ["SLE_blood", "CD_ibdverse"]),
        ]:
            r[key + "_dir"], r[key + "_p"] = pc([z for z in a if fn(z)], y, pv)
        out.append(r)
    for pre in ("", "adj_", "healthy_", "novel_", "holdout_"):
        adjust(out, pre + "p", pre + "q")
    save("atlas/recurrence.tsv", out)


def resid(D, x):
    return x - D @ (np.linalg.pinv(D) @ x)


def cor(a, b):
    return np.dot(a, b) / max(np.linalg.norm(a) * np.linalg.norm(b), 1e-12)


def pcor(D, x, y):
    a = resid(D, x)
    b = resid(D, y)
    r = cor(a, b)
    df = len(a) - np.linalg.matrix_rank(D) - 1
    return r, 2 * t.sf(abs(r) * np.sqrt(df / max(1 - r * r, 1e-16)), df) if df >= 3 else 1


def couple():
    scores = group(read("atlas/scores.tsv.gz"), "contrast", "program")
    exclusive = {
        (s["program"], s["excluded"], s["contrast"], s["donor"]): float(s["score"])
        for s in read("atlas/exclusive.tsv.gz")
    }
    rows = []
    rng = np.random.default_rng(1753881)
    for (j,) in group([r for r in main if r["main"] == "1"], "contrast"):
        s = {r["lineage"]: {z["donor"]: z for z in obs} for r, obs, *_ in get(j)}
        if not {"T", "MonoMac"} <= s.keys():
            continue
        rec = next(x for x in main if x["contrast"] == j)
        adj = next(read(locate(j) / "summary.tsv"))["adjust"]
        meta = s["T"]
        ids = sorted(meta.keys() & s["MonoMac"].keys())
        m = [meta[i] for i in ids]
        case = np.array([z["arm"] == "case" for z in m])
        if min(sum(case), sum(~case)) < 5:
            continue
        D = np.c_[matrix(m, adj), case]
        W = D.copy()
        for h in ["T", "MonoMac"]:
            v = [s[h][i] for i in ids]
            assert all(x["arm"] == z["arm"] for x, z in zip(m, v))
            W = np.c_[
                W,
                np.log([float(b["umi"]) for b in v]),
                np.log(
                    [(int(b["cells"]) + 0.5) / (b["retained"] - int(b["cells"]) + 0.5) for b in v]
                ),
            ]
        if len(m) - np.linalg.matrix_rank(D) < 6:
            continue
        A = {
            k: {r["donor"]: float(r["score"]) for r in scores[j, k]}
            for k in G
            if P[k]["lineage"] in ["T", "MonoMac"] and (j, k) in scores
        }
        Y = {k: np.array([d[x] for x in ids]) for k, d in A.items()}
        # residual permutations within diagnosis. Same permutations across all pairs.
        pi = np.tile(np.arange(len(m)), (49999, 1))
        for a in [case, ~case]:
            pi[:, a] = rng.permuted(pi[:, a], axis=1)
        for u, v in itertools.product(
            [k for k in A if P[k]["lineage"] == "T"], [k for k in A if P[k]["lineage"] == "MonoMac"]
        ):
            if u[:2] != v[:2] or j == P[u]["train_job"]:
                continue
            x = Y[u]
            y = Y[v]
            r, p = pcor(D, x, y)
            w, pw = pcor(W, x, y)
            nx = np.array([exclusive[u, v, j, i] for i in ids])
            ny = np.array([exclusive[v, u, j, i] for i in ids])
            rex, pex = pcor(W, nx, ny)
            x0 = resid(D, x)
            ry = resid(D, y)
            z = ry[pi]
            # Residual projection in the denominator. Orthogonality of x0 avoids projecting z for the numerator.
            Q = np.linalg.svd(D, full_matrices=False)[0][:, : np.linalg.matrix_rank(D)]
            sims = (z @ x0) / np.maximum(
                1e-12, np.linalg.norm(x0) * np.sqrt(np.maximum(0, ry @ ry - ((z @ Q) ** 2).sum(1)))
            )
            pperm = (np.sum(abs(sims) >= abs(r) - 1e-12) + 1) / 50000
            rr = []
            for a in [case, ~case]:
                n = a.sum() - np.linalg.matrix_rank(D[a]) - 2
                rr.append((pcor(D[a], x[a], y[a])[0], n))
            f, g = rr
            delta = se = ""
            if min(f[1], g[1]) >= 5:
                delta = np.arctanh(f[0]) - np.arctanh(g[0])
                se = np.sqrt(1 / f[1] + 1 / g[1])
            rows.append(
                dict(
                    pair=u + "__" + v,
                    t_program=u,
                    myeloid_program=v,
                    contrast=j,
                    organ=rec["organ"],
                    n1=sum(case),
                    n0=sum(~case),
                    n_shared=len(set(G[u]) & set(G[v])),
                    cor=r,
                    p=p,
                    adjusted_cor=w,
                    adj_p=pw,
                    p_perm=pperm,
                    exclusive_cor=rex,
                    exclusive_p=pex,
                    cor1=f[0] if f[1] >= 5 else "",
                    cor0=g[0] if g[1] >= 5 else "",
                    delta_z=delta,
                    se=se,
                )
            )
    adjust(rows)
    save("atlas/pairs.tsv", rows)
    out = []
    for (pair,), a in group(rows, "pair").items():
        first = a[0]
        q = dict(pair=pair, n=len(a), organs=len(group(a, "organ")), shared=first["n_shared"])
        for pre, y, pv in [
            ("", "cor", "p"),
            ("adj_", "adjusted_cor", "adj_p"),
            ("perm_", "cor", "p_perm"),
            ("exclusive_", "exclusive_cor", "exclusive_p"),
        ]:
            q[pre + "dir"], q[pre + "p"] = pc(a, y, pv)
        # Diagnosis differences as a separate (exploratory) family. Random effects via DL.
        sel = [r for r in a if r["se"] != ""]
        q.update(k_delta=len(sel), meta_z="", delta_p="")
        if len(sel) >= 3:
            y = np.array([r["delta_z"] for r in sel])
            w = np.array([r["se"] ** -2 for r in sel])
            mu = np.average(y, weights=w)
            tau = max(
                0, (sum(w * (y - mu) ** 2) - len(w) + 1) / (w.sum() - (w * w).sum() / w.sum())
            )
            w = 1 / (1 / w + tau)
            d = np.average(y, weights=w)
            q.update(meta_z=d, delta_p=2 * norm.sf(abs(d) * np.sqrt(sum(w))))
        out.append(q)
    for pre in ("", "adj_", "perm_", "delta_", "exclusive_"):
        adjust(out, pre + "p", pre + "q")
    save("atlas/pair_recurrence.tsv", out)


if __name__ == "__main__":
    synthesis()
    couple()
