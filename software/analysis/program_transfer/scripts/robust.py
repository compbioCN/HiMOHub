from coordination import *
from scipy.stats import spearmanr


# Independently reconstruct all 70 pairs with nonoverlapping genes, including sensitivity to outliers.
def cj(x, y, D):
    r = []
    A = np.linalg.pinv(D)
    diag = 1 - (D * A.T).sum(1)
    a = resid(D, x)
    b = resid(D, y)
    m = np.maximum(diag, 1e-12)
    loo = (a @ b - a * b / m) / np.sqrt(
        np.maximum((a @ a - a * a / m) * (b @ b - b * b / m), 1e-18)
    )
    return loo


ex = {
    (x["program"], x["excluded"], x["contrast"], x["donor"]): float(x["score"])
    for x in read("atlas/exclusive.tsv.gz")
}
out = []
dots = []
for (job,), rows in group(read("atlas/pairs.tsv"), "contrast").items():
    md = {k["lineage"]: {x["donor"]: x for x in m} for k, m, *_ in get(job)}
    ids = sorted(set(md["MonoMac"]) & set(md["T"]))
    m = [md["T"][k] for k in ids]
    case = np.array([r["arm"] == "case" for r in m])
    adj = next(read(locate(job) / "summary.tsv"))["adjust"]
    D = np.c_[matrix(m, adj), case]
    for lin in ("T", "MonoMac"):
        v = [md[lin][k] for k in ids]
        D = np.c_[
            D,
            np.log([float(x["umi"]) for x in v]),
            np.log([(int(x["cells"]) + 0.5) / (x["retained"] - int(x["cells"]) + 0.5) for x in v]),
        ]
    for z in rows:
        u = z["t_program"]
        v = z["myeloid_program"]
        x = np.array([ex[u, v, job, k] for k in ids])
        y = np.array([ex[v, u, job, k] for k in ids])
        r, p = pcor(D, x, y)
        assert abs(r - float(z["exclusive_cor"])) < 1e-9
        rr, pp = pcor(D, rankdata(x), rankdata(y))
        loo = cj(x, y, D)
        out.append(
            dict(
                pair=z["pair"],
                contrast=job,
                organ=z["organ"],
                n=len(m),
                exclusive_cor=r,
                p=p,
                rank_cor=rr,
                rank_p=pp,
                min_loo=min(loo),
                max_loo=max(loo),
                rho_cases=spearmanr(x[case], y[case]).statistic,
                rho_reference=spearmanr(x[~case], y[~case]).statistic,
            )
        )
        if z["pair"] == "BM_T_04__BM_MonoMac_01":
            for i, key in enumerate(ids):
                sel = np.arange(len(ids)) != i
                assert np.isclose(loo[i], pcor(D[sel], x[sel], y[sel])[0])
                dots.append(
                    dict(
                        contrast=job,
                        donor=key,
                        arm=m[i]["arm"],
                        t_only=x[i],
                        mono_only=y[i],
                        residual_T=resid(D, x)[i],
                        residual_MonoMac=resid(D, y)[i],
                    )
                )
sub = []
for (pair,), a in group(out, "pair").items():
    for mask in ["none"] + sorted({z["organ"] for z in a}):
        x = [z for z in a if z["organ"] != mask]
        dr, p = pc(x, "exclusive_cor", "p")
        d1, p1 = pc(x, "rank_cor", "rank_p")
        sub.append(
            dict(pair=pair, omit=mask, direction=dr, p=p, rank_direction=d1, rank_p=p1, n=len(x))
        )
for _, g in group(sub, "omit").items():
    adjust(g)
    adjust(g, "rank_p", "rank_q")
save("atlas/robust_pairs.tsv", out)
save("atlas/omit_organ.tsv", sub)
save("atlas/ifn_donors.tsv", dots)
