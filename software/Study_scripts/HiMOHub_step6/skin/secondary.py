from data import *
from scipy.stats import t as student
from scipy.stats import spearmanr


def num(x):
    return float("%.8g" % x)


def readout(name, source, contrast, x, y=None):
    x = np.asarray(x)
    m = len(x)
    a = x.mean()
    u = x.var(ddof=1) / m
    df = m - 1
    n = 0
    if y is not None:
        y = np.asarray(y)
        n = len(y)
        a -= y.mean()
        v = y.var(ddof=1) / n
        df = (u + v) ** 2 / (u**2 / (m - 1) + v**2 / (n - 1))
        u += v
    ci = student.ppf(0.975, df) * np.sqrt(u)
    out.append(
        dict(
            method=name,
            source=source,
            comparison=contrast,
            n=m,
            n_ref=n,
            effect=num(a),
            low=num(a - ci),
            high=num(a + ci),
        )
    )


def tissue(k, kb):
    sx = sget(k)
    sb = sget(kb)

    def delta(k):
        z = defaultdict(dict)
        for r, v in zip(sget(k), a[k]):
            if r["site"] in ["L", "B"]:
                z[r["person"]][int(r["day"])] = v
        return {i: w[84] - w[0] for i, w in z.items() if 84 in w and 0 in w}

    s, b = delta(k), delta(kb)
    ids = sorted(set(s) & set(b))
    x = np.array([s[i] for i in ids])
    y = np.array([b[i] for i in ids])
    for c, v in zip(["skin", "blood", "skin-blood"], [x, y, x - y]):
        readout(method, k + "+" + kb, c, v)
    rho, p = spearmanr(x, y)
    corr.append(
        dict(method=method, source=k + "+" + kb, n=len(ids), spearman=num(rho), p_nominal=num(p))
    )


def arm(k, name):
    d = defaultdict(dict)
    for r, v in zip(sget(k), a[k]):
        if r["arm"] == name:
            d[r["person"]][r["site"] + r["day"]] = v
    keys = ["L0", "N0", "L84"] + (["N84"] if k == "201827" else [])
    z = np.array([[v[c] for c in keys] for v in d.values() if all(c in v for c in keys)])
    return z.T


logs = {(r["source"], r["sample"]): float(r["mean_log"]) for r in read(dk / "log.tsv")}
det = [r["symbol"] for r in read("detection.tsv") if r["both"] == "1"]
base = {(r["source"], r["sample"]): float(r["SK1"]) for r in read("scores.tsv")}
out = []
corr = []
for method in ["full_log", "core_rank", "full_rank"]:
    a = {}
    for k in [*ae[:2], "137218", "137220", "201827", "268958"]:
        if method == "core_rank":
            g, x = get(k)
            assert np.isin(g, det).sum() >= 15
            a[k] = x[:, np.isin(g, det)].mean(1)
        else:
            a[k] = np.array(
                [(logs if method == "full_log" else base)[k, r["sample"]] for r in sget(k)]
            )
    for k, kb in [("137218", "137220"), (ae[0], ae[1])]:
        tissue(k, kb)
    if method == "core_rank":
        continue
    for k, drug in [("201827", "Secukinumab"), ("268958", "Brodalumab")]:
        h = np.array([v for r, v in zip(sget(k), a[k]) if r["site"] == "H"])
        v = arm(k, drug)
        l, n, w = v[:3]
        readout(method, k, "Lt-N0", w - n)
        readout(method, k, "Lt-H", w, h)
        if k == "201827":
            t = v[-1]
            l0, n0, w0, t0 = arm(k, "Placebo")
            readout(method, k, "Lt-Nt", w - t)
            readout(method, k, "dL_adjusted", w - l, w0 - l0)
            readout(method, k, "dN_adjusted", t - n, t0 - n0)
            readout(method, k, "dGap_adjusted", w - l - t + n, w0 - l0 - t0 + n0)
save("secondary.tsv", out)
save("correlation.tsv", corr)
