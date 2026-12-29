"""Donor-level state abundance, module rates and symmetric composition decomposition."""

from score import *

outdir = "omitted/" if "--exclude-programs" in sys.argv else "states/"


def partition(y, w):
    # y is summed module count per donor and state. w is corresponding total UMI
    tw = w.sum(-1, keepdims=True)
    return (w / tw), (1.0e4 * y / tw)


def separate(x, y, case, design0, rng):
    nc = len(x)
    a = np.flatnonzero(case)
    b = np.flatnonzero(~case)
    if design0 is not None:
        a, b = design0.T
        i = rng.integers(0, len(a), (999, len(a)))
        j = i
    else:
        i = rng.integers(0, len(a), (999, len(a)))
        j = rng.integers(0, len(b), (999, len(b)))
    i = np.vstack([a, a[i]])
    j = np.vstack([b, b[j]])
    wa = x[i].mean(1)
    wb = x[j].mean(1)
    ta = y[i].mean(1)
    tb = y[j].mean(1)
    r1 = ta / np.maximum(wa, 1.0e-18)
    r0 = tb / np.maximum(wb, 1.0e-18)
    both = (wa > 0) & (wb > 0)
    res = {}
    for k, z in [
        ("total", ta - tb),
        ("mixture", (wa - wb) * 0.5 * (r1 + r0) * both),
        ("within", (wa + wb) * 0.5 * (r1 - r0) * both),
        ("unallocated", (ta - tb) * ~both),
    ]:
        v = z.sum(1)
        res[k] = v[0]
        res[k + "_lo"], res[k + "_hi"] = np.quantile(v[1:], [0.025, 0.975])
    assert abs(res["total"] - res["mixture"] - res["within"] - res["unallocated"]) < 1e-5
    return res


if __name__ == "__main__":
    comp = group(read(outdir + "composition.tsv.gz"), "contrast", "lineage")
    mo = defaultdict(list)
    for r in read(outdir + "module_counts.tsv.gz"):
        mo[r["contrast"], r["state"].split(".")[0], r["program"]].append(r)
    tests = {(v["dataset"], v["label"]): v for v in read("atlas/tests.tsv")}
    meta = []
    decs = []
    rates = []
    for key, j, d in folders():
        if key not in ["v1", "v2"]:
            continue
        z = next(read(d / "summary.tsv"))
        p = pref(key, j)
        qc = {x["donor"]: x for x in read(d / "qc.tsv")}
        for (lin,), items in group(read(d / "pseudobulk.tsv"), "lineage").items():
            if not comp.get((j, lin)) or tests.get((p, lin), {}).get("status") != "ok":
                continue
            m = [
                r
                for r in items
                if int(r["cells"]) >= 20
                and int(r["umi"]) >= 10000
                and int(qc[r["donor"]]["kept"]) >= 100
            ]
            pos = {a["donor"]: i for i, a in enumerate(m)}
            case = np.array([r["arm"] == "case" for r in m])
            D = design(z, m)
            pair = z["adjust"] == "paired"
            states = sorted(set(r["state"] for r in comp[j, lin]))
            ii = {s: i for i, s in enumerate(states)}
            X = np.zeros((len(m), len(states)))
            N = X.copy()
            for v in comp[j, lin]:
                if v["donor"] not in pos:
                    continue
                i = pos[v["donor"]]
                h = ii[v["state"]]
                X[i, h] = float(v["fraction"]) * 100
                N[i, h] = int(v["state_umi"])
            assert np.allclose(X.sum(1), 100) and np.allclose(
                N.sum(1), [float(x["umi"]) for x in m]
            ), j
            ab = regress(D, X, pair)
            if ab is None:
                continue
            row = dict(
                contrast=j,
                project=z["source"],
                disease_id=z["disease_id"],
                tissue=z["tissue"],
                lineage=lin,
                n1=len(D) if pair else int(case.sum()),
                n0=len(D) if pair else int(sum(~case)),
                adjust=z["adjust"],
            )
            for s, u in zip(states, ab):
                meta.append(dict(**row, state=s, **u))
            for k in progs:
                if progs[k]["lineage"] != lin or not mo[j, lin, k]:
                    continue
                Y = N * 0
                for v in mo[j, lin, k]:
                    if v["donor"] in pos:
                        Y[pos[v["donor"]], ii[v["state"]]] = float(v["module_umi"])
                x, y = partition(Y, N)
                decs.append(
                    dict(
                        **row,
                        program=k,
                        **separate(
                            x, y, case, D if pair else None, np.random.default_rng(seed(k + j))
                        ),
                    )
                )
                for s, h in ii.items():
                    sel = np.flatnonzero(
                        (X[:, h] * np.array([int(a["cells"]) for a in m]) / 100 >= 19.99)
                        & (N[:, h] >= 1e4)
                    )
                    if min(case[sel].sum(), sum(~case[sel])) < 4:
                        continue
                    Z = design(z, [m[i] for i in sel])
                    v = np.log2(1 + 1.0e6 * Y[sel, h] / N[sel, h])
                    if pair and len(Z) < 4:
                        continue
                    e = regress(Z, v[:, None], pair)
                    if e and e[0]["se"] > 1e-9:
                        rates.append(
                            dict(
                                **{u: c for u, c in row.items() if u not in ["n1", "n0"]},
                                program=k,
                                state=s,
                                n1=len(Z) if pair else case[sel].sum(),
                                n0=len(Z) if pair else sum(~case[sel]),
                                **e[0],
                            )
                        )
    for f, a in [("proportions", meta), ("rates", rates)]:
        adjust(a)
        save(outdir + "" + f + ".tsv", a)
    save(outdir + "decomposition.tsv", decs)
    print(len(meta), len(rates), len(decs))
