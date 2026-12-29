from common5 import *
from scipy.optimize import brentq


def meta(a):
    n = len(a)
    b = np.array([float(r["effect"]) for r in a])
    v = np.array([float(r["se"]) ** 2 for r in a])
    df = n - 1

    def stats(tau):
        w = 1 / (v + tau)
        m = w @ b / sum(w)
        return m, w @ ((b - m) ** 2), sum(w)

    q = stats(0)[1]
    tau = 0 if q <= df else brentq(lambda x: stats(x)[1] - df, 0, 1000)
    m, qt, W = stats(tau)
    return dict(
        **ci(m, np.sqrt(max(1, qt / df) / W), df), tau2=tau, I2=max(0, 1 - df / max(q, 1e-16)) * 100
    )


def partial(a):
    n = len(a)
    s = []
    for sign in [1, -1]:
        u = sorted(
            (float(r["p"]) / 2 if sign * float(r["effect"]) > 0 else 1 - float(r["p"]) / 2)
            for r in a
        )
        s.append((min(1.0, (n - 1) * u[1]), sign))
    return min(1, 2 * min(s)[0]), min(s)[1]


def order(x):
    v = [int(x[t]) for t in ("n1", "n0")]
    return (-min(v), -sum(v), x["contrast"])


if __name__ == "__main__":
    d = {r["idx"]: r for r in rd("atlas/contrasts.tsv")}
    E = [dict(d[r["idx"]], **r) for r in rd("atlas/effects.tsv")]
    A = [r for r in E if r["design"] in ("case_ref", "local") and r["compartment"] != "unpooled"]
    keys = ["design", "disease_id", "compartment", "program"]
    pick = []
    summ = []
    test = []
    for key, a in sorted(groups(A, *keys, "block").items()):
        x = min(a, key=order)
        pick.append(dict(x, alternates=",".join(r["idx"] for r in a if r != x)))
    for key, a in sorted(groups(pick, *keys).items()):
        n = len(a)
        if n < 2:
            continue
        r = dict(zip(keys, key))
        r.update(
            k=n,
            n1=sum(int(z["n1"]) for z in a),
            n0=sum(int(z["n0"]) for z in a),
            indices=",".join(z["idx"] for z in a),
            **meta(a),
        )
        x = r["effect"]
        p, sg = partial(a)
        loo = (
            [meta(a[:j] + a[j + 1 :])["effect"] for j in range(n)]
            if n > 2
            else [float(z["effect"]) for z in a]
        )
        r.update(
            agree=sum(float(z["effect"]) * x > 0 for z in a),
            rep_p=p,
            sign=sg,
            loo_low=min(loo),
            loo_high=max(loo),
            no_flip=int(all(z * x > 0 for z in loo)),
            drop_gene_all=int(all(z["drop_gene_same"] == "1" for z in a)),
            clean_flip=sum(
                z["no_flags"] != "" and float(z["no_flags"]) * float(z["effect"]) < 0 for z in a
            ),
            n_clean=sum(z["no_flags"] != "" for z in a),
        )
        summ.append(r)
    for key, a in sorted(groups(summ, "design", "disease_id", "program").items()):
        for u, v in combinations(a, 2):
            L, R = [
                [
                    x
                    for x in pick
                    if x["idx"] in c["indices"].split(",") and x["program"] == c["program"]
                ]
                for c in [u, v]
            ]
            shared = set(x["block"] for x in L) & set(x["block"] for x in R)
            L, R = [[x for x in g if x["block"] not in shared] for g in (L, R)]
            if min(len(L), len(R)) < 2:
                continue
            l, h = meta(L), meta(R)
            se = np.hypot(l["se"], h["se"])
            df = se**4 / (l["se"] ** 4 / (len(L) - 1) + h["se"] ** 4 / (len(R) - 1))
            test.append(
                dict(
                    design=key[0],
                    disease_id=key[1],
                    program=key[2],
                    tissue1=u["compartment"],
                    tissue0=v["compartment"],
                    excluded_shared=len(shared),
                    k1=len(L),
                    k0=len(R),
                    b1=l["effect"],
                    b0=h["effect"],
                    df=df,
                    **ci(l["effect"] - h["effect"], se, df),
                    indices1=",".join(z["idx"] for z in L),
                    indices0=",".join(z["idx"] for z in R),
                )
            )
    adjust(summ)
    adjust(summ, "rep_p", "rep_q")
    adjust(test)
    for r in summ:
        r.update(
            replicated=int(r["rep_q"] < 0.05 and r["effect"] * r["sign"] > 0 and r["no_flip"]),
            both=int(
                r["rep_q"] < 0.05 and r["effect"] * r["sign"] > 0 and r["no_flip"] and r["q"] < 0.05
            ),
        )
    save("atlas/meta.tsv", summ)
    save("atlas/representatives.tsv", pick)
    save("atlas/tissue.tsv", test)
    print(
        "contexts",
        len(summ),
        Counter((x["design"], x["replicated"], x["both"]) for x in summ),
        "tests",
        len(test),
        sum(x["q"] < 0.05 for x in test),
    )
    for r in sorted(test, key=lambda r: r["p"])[:8]:
        print(
            r["disease_id"],
            r["tissue1"],
            r["tissue0"],
            r["program"],
            "%.2f %.2f p%.3g q%.3g" % (r["b1"], r["b0"], r["p"], r["q"]),
        )
    for r in summ:
        if r["disease_id"] == "08.01":
            print(
                "PD",
                r["design"],
                r["program"],
                r["k"],
                "%.2f %.3g %.3g %.2f" % (r["effect"], r["q"], r["rep_q"], r["I2"]),
            )
