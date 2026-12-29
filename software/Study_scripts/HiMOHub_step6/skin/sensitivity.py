from data import *
from scipy.stats import t as student

rng = np.random.default_rng(88082)
programs = {r["program"]: r["panel"].split(",") for r in read("programs.tsv")}
weights = list(read("weights.tsv"))
gene = np.array([r["symbol"] for r in weights])
models = np.load(dk / "models.npz")


def ids(k, arm, needN=True):
    s = sget(k)
    d = defaultdict(dict)
    for i, r in enumerate(s):
        if r["arm"] == arm:
            d[r["person"]][r["site"] + r["day"]] = i
    cols = ["L0", "N0", "L84"] + (["N84"] if needN else [])
    a = np.array([[v[c] for c in cols] for v in d.values() if all(c in v for c in cols)])
    return a.T


def idx(k):
    return [i for i, r in enumerate(sget(k)) if r["site"] == "H"]


def f(z):
    return float("%.8g" % z)


def stat(x, y):
    se = np.sqrt(x.var(axis=-1, ddof=1) / x.shape[-1] + y.var(axis=-1, ddof=1) / y.shape[-1])
    return (x.mean(-1) - y.mean(-1)) / se


def boot(n):
    return rng.integers(n, size=(10000, n))


def ci(v):
    return [f(a) for a in np.percentile(v, [2.5, 97.5])]


g1, x = get("201827")
g2, y = get("268958")
a = ids("201827", "Secukinumab")
b = ids("201827", "Placebo")
c = ids("268958", "Brodalumab", False)
ab = boot(a.shape[1])
bb = boot(b.shape[1])
pmt = rng.random((10000, a.shape[1] + b.shape[1])).argsort(1)
sensitivity = []
perms = []
ratios = []
directions = []
for p, panel in programs.items():

    def inside(m):
        return gene[np.argsort(-np.array([float(r[p]) for r in weights]))[:m]]

    ref = np.array([float(r[p]) for r in weights])
    variants = {"top30": panel, "top15": inside(15), "top50": inside(50)}
    if p == "SK1":
        variants["no_S100"] = [r for r in panel if not r.startswith("S100")]
        for k in range(2, 8):
            mat = models[str(k)]
            variants["K" + str(k)] = gene[np.argsort(-mat[np.argmax(mat @ ref)])[:30]]
        for sym in panel:
            variants["exclude_" + sym] = [r for r in panel if r != sym]
    for label, genes in variants.items():
        m = np.isin(g1, genes)
        n = np.isin(g2, genes)
        u = x[:, m].mean(1)
        v = y[:, n].mean(1)

        def delta(q):
            l, n, w, t = u[q]
            return np.array([w - l, t - n, w - l - t + n])

        dx, dy = delta(a), delta(b)
        l, n0, w, t = u[a]
        z, m0, w2 = v[c]
        h = u[idx("201827")]
        h2 = v[idx("268958")]
        net = dx.mean(1) - dy.mean(1)
        sensitivity.append(
            dict(
                program=p,
                variant=label,
                n1=m.sum(),
                n2=n.sum(),
                dL=f(net[0]),
                dN=f(net[1]),
                d_gap=f(net[2]),
                G201827_Lt_N0=f((w - n0).mean()),
                G201827_Lt_Nt=f((w - t).mean()),
                G201827_Lt_H=f(w.mean() - h.mean()),
                G268958_Lt_N0=f((w2 - m0).mean()),
                G268958_Lt_H=f(w2.mean() - h2.mean()),
            )
        )
        if label != "top30":
            continue
        for k, ls, nl, hc, nt in [("201827", w, n0, h, t), ("268958", w2, m0, h2, None)]:
            for c1, c2, datum in [("Lt<=N0_and_Lt>HCmedian", nl, hc), ("Lt<=N0_and_Lt>Nt", nl, nt)]:
                if datum is None:
                    continue
                bs = boot(len(ls))
                clean = datum if datum is nt else np.median(datum)
                cs = (
                    datum[bs]
                    if datum is nt
                    else np.median(datum[boot(len(datum))], axis=1)[:, None]
                )
                hit = (ls <= nl) & (ls > clean)
                pboot = ((ls[bs] <= nl[bs]) & (ls[bs] > cs)).mean(1)
                lo, hi = ci(pboot)
                directions.append(
                    dict(
                        program=p,
                        source=k,
                        contrast=c1,
                        hit=hit.sum(),
                        denom=len(hit),
                        fraction=f(hit.mean()),
                        low=lo,
                        high=hi,
                    )
                )
        if p == "SK1":
            netb = dx[:, ab].mean(2) - dy[:, bb].mean(2)
            lo, hi = ci(netb[1] / netb[0])
            ratios.append(
                dict(
                    program=p,
                    ratio="control_adjusted_dN_over_dL",
                    estimate=f(net[1] / net[0]),
                    low=lo,
                    high=hi,
                    draws=ab.shape[0],
                    dL_cross_zero=int((netb[0] >= 0).sum()),
                )
            )
        for contrast, u0, v0 in zip(["dL", "dN", "d(L-N)"], dx, dy):
            zz = np.r_[u0, v0][pmt]
            h0 = stat(zz[:, : len(u0)], zz[:, len(u0) :])
            pv = (1 + (abs(h0) >= abs(stat(u0, v0))).sum()) / (1 + len(h0))
            perms.append(
                dict(
                    program=p,
                    contrast=contrast,
                    delta=f(u0.mean() - v0.mean()),
                    p_perm=f(pv),
                    p_bonf=f(min(1, pv * 12)),
                )
            )
save("sensitivity.tsv", sensitivity)
save("reference_switch.tsv", directions)
save("permutation.tsv", perms)
save("reference_ratio.tsv", ratios)
