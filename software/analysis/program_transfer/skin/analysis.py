from data import *
from scipy.stats import t as student
from scipy.stats import false_discovery_control
from scipy.special import stdtr

panels = {r["program"]: r["panel"].split(",") for r in read("programs.tsv")}


def num(x):
    return float("%.8g" % x)


def score():
    qc = []
    rows = []
    for k in cohorts + ae:
        g, x = get(k)
        s = sget(k)
        d = {}
        for p, panel in panels.items():
            mask = np.isin(g, panel)
            a = x[:, mask]
            d[p] = a.mean(1)
            qc.append(
                dict(
                    source=k,
                    program=p,
                    background=len(g),
                    n_samples=len(s),
                    n_genes=mask.sum(),
                    miss=",".join(sorted(set(panel) - set(g))),
                    n_variable=int((np.std(a, axis=0) > 1).sum()),
                )
            )
            assert mask.sum() >= 24, (k, p, mask.sum())
        rows.extend(dict(**r, **{p: num(d[p][i]) for p in panels}) for i, r in enumerate(s))
    save("coverage.tsv", qc)
    save("scores.tsv", rows)
    return rows


rows = score()
results = []


def test(fam, contrast, x, y=None, adjust=None, arm="", time=0, name=None):
    # x, y are arrays of independent persons. For paired tests x is their within-person contrast.
    a = np.asarray(x)
    b = np.asarray(y) if y is not None else None
    n = len(a)
    m = len(b) if b is not None else 0
    if n < 3 or (y is not None and m < 3):
        return
    kind = "paired"
    eff = a.mean()
    se = a.std(ddof=1) / np.sqrt(n)
    df = n - 1
    if b is not None:
        eff -= b.mean()
        vx = se**2
        vy = b.var(ddof=1) / m
        se = np.sqrt(vx + vy)
        df = (vx + vy) ** 2 / (vx**2 / (n - 1) + vy**2 / (m - 1))
        kind = "Welch"
    if adjust is not None:
        h = np.array(adjust)
        X = np.vstack(
            [np.ones(n + m), np.r_[np.ones(n), np.zeros(m)]]
            + [(h == i).astype(float) for i in sorted(set(h))[1:]]
        ).T
        assert np.linalg.matrix_rank(X) == X.shape[1]
        proj = np.linalg.pinv(X)
        lev = np.sum(proj.T * X, 1)
        assert lev.max() < 0.999
        z = np.r_[a, b]
        beta = proj @ z
        eff = beta[1]
        df = len(z) - len(beta)
        se = np.linalg.norm(proj[1] * (z - X @ beta) / (1 - lev))
        kind = "arm_HC3"
    ci = student.ppf(0.975, df) * se
    results.append(
        dict(
            family=fam,
            source=name or k,
            arm=arm,
            day=time,
            program=p,
            contrast=contrast,
            method=kind,
            n_1=n,
            n_2=m,
            mean_1=num(a.mean()),
            mean_2="" if b is None else num(b.mean()),
            effect=num(eff),
            low=num(eff - ci),
            high=num(eff + ci),
            p=num(2 * stdtr(df, -abs(eff / se))),
            q="",
        )
    )


def one(d, st, t=0):
    return np.array([d[i][st, t] for i in sorted(d) if (st, t) in d[i]])


def paired(d, *keys):
    ids = [i for i in sorted(d) if all(key in d[i] for key in keys)]
    return ids, np.array([[d[i][key] for i in ids] for key in keys])


def group(d, arms, arm):
    return {i: v for i, v in d.items() if arms[i] == arm}


def donors(k, dx="PSO"):
    d = defaultdict(dict)
    for r in rows:
        if r["source"] != k or r["dx"] != dx:
            continue
        z = (r["site"], int(r["day"]))
        assert z not in d[r["person"]]
        d[r["person"]][z] = float(r[p])
    return d


def compare(contrast, x, y, time=0, arm="", name=None):
    test("reference", contrast, x, y, arm=arm, time=time, name=name)


for p in panels:
    for k in cohorts + ae:
        d = donors(k)
        ad = donors(k, "AD")
        h = one(donors(k, "HC"), "H")
        arms = {r["person"]: r["arm"] for r in rows if r["source"] == k and r["dx"] == "PSO"}
        resp = {r["person"]: r["pasi75"] for r in rows if r["source"] == k}
        fam = "training" if k in train else "baseline"
        for dx, a in [("PSO", d), ("AD", ad)]:
            _, (l, n) = paired(a, ("L", 0), ("N", 0))
            test(fam, dx + "_L-N", l - n)
            test(fam, dx + "_L-H", l, h)
            test(fam, dx + "_N-H", n, h)
            if dx == "PSO":
                ps = l - n
            else:
                test("specificity" if k not in train else "training", "PSO(L-N)-AD(L-N)", ps, l - n)
        if k in ("201827", "268958"):
            for t in [84, 364] if k == "201827" else [28, 84]:
                changes = {}
                for arm in sorted(set(arms.values())):
                    if t == 364 and arm == "Placebo":
                        continue
                    a = group(d, arms, arm)
                    keys = [("L", 0), ("N", 0), ("L", t)] + ([("N", t)] if k == "201827" else [])
                    ids, v = paired(a, *keys)
                    l, n, w = v[:3]
                    compare("L0-H", l, h, t, arm)
                    compare("N0-H", n, h, t, arm)
                    compare("Lt-H", w, h, t, arm)
                    test("reference", "Lt-N0", w - n, arm=arm, time=t)
                    test("reference", "L0-N0", l - n, arm=arm, time=t)
                    if len(v) == 4:
                        u = v[3]
                        compare("Nt-H", u, h, t, arm)
                        test("reference", "Lt-Nt", w - u, arm=arm, time=t)
                        changes[arm] = (w - l, u - n, (w - u) - (l - n))
                if k == "201827" and t == 84:
                    for c, x, y in zip(
                        ["dL", "dN", "d(L-N)"], changes["Secukinumab"], changes["Placebo"]
                    ):
                        test("controlled", c, x, y, time=t, arm="Secukinumab-Placebo")
        st = "B" if k in ["137220", ae[1]] else "S" if k == "178228" else "L"
        times = sorted({time for a in d.values() for site, time in a if site == st and time > 0})
        for t in times:
            for arm in sorted(set(arms.values())):
                if k == "201827" and t == 364 and arm == "Placebo":
                    continue
                a = group(d, arms, arm)
                _, (x, y) = paired(a, (st, 0), (st, t))
                test("trajectory", st + "t-" + st + "0", y - x, arm=arm, time=t)
        if k in ["137218", ae[0]]:
            kb = ae[1] if k == ae[0] else "137220"
            blood = donors(kb)
            for t in times:
                z = {i: {**d[i], **blood[i]} for i in set(d) & set(blood)}
                ids, (l, w, b, f) = paired(z, ("L", 0), ("L", t), ("B", 0), ("B", t))
                for c, x in [("skin", w - l), ("blood", f - b), ("skin-blood", w - l - f + b)]:
                    test("tissue", c, x, time=t, name=k + "+" + kb)
        if k in ["117239"] + ae:
            for t in [0, 7, 84]:
                ids, (x, y) = paired(d, (st, 0), (st, t))
                z = x if t == 0 else y - x
                a = [u for u, i in enumerate(ids) if resp[i] == "R"]
                b = [u for u, i in enumerate(ids) if resp[i] == "NR"]
                test(
                    "response",
                    "R-NR_" + ("baseline" if t == 0 else "change"),
                    z[a],
                    z[b],
                    adjust=[arms[ids[j]] for j in a + b],
                    time=t,
                )
for fam in set(r["family"] for r in results):
    arr = [r for r in results if r["family"] == fam]
    q = false_discovery_control([r["p"] for r in arr])
    for r, value in zip(arr, q):
        r["q"] = num(value)
save("effects.tsv", results)
for fam in ["controlled", "response", "tissue", "reference", "specificity"]:
    save(fam + ".tsv", (r for r in results if r["family"] == fam))
