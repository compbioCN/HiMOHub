from common import *
from scipy.stats import fisher_exact

recovery = {
    (r["series"], r["program"], r["contrast"]): r
    for r in read("mp_recovery.tsv" if new else "recovery.tsv")
}
controlled = {
    (r["model"], r["program"]): r for r in read("mp_controlled.tsv" if new else "controlled.tsv")
}
response = {
    (r["model"], r["program"], r["measure"]): r
    for r in read("mp_response.tsv" if new else "response.tsv")
}
E = {(r["model"], r["program"]): r for r in read("mp_effects.tsv" if new else "effects.tsv")}
T = {(r["model"], r["pair"]): r["response"] for r in read(prev / "response_labels.tsv")}


def both(rows, desired):
    if any(x is None for x in rows):
        return 1.0
    return max(
        1 - float(x["p"]) / 2 if float(x["effect"]) * s <= 0 else float(x["p"]) / 2
        for x, s in zip(rows, desired)
    )


outc = []
for p in G:
    a = []
    b = []
    for k in ("A16", "A258"):
        a += [recovery.get((k, p, g)) for g in ("L0-H", "Lt-L0", "Lt-H")]
        b.append(controlled.get((k, p)))
    d1 = both(a, [1, -1, 1] * 2)
    d2 = both(a, [-1, 1, -1] * 2)
    sign = 1 if d1 <= d2 else -1
    outc.append(
        dict(
            program=p,
            complete=int(None not in a + b),
            baseline_sign=sign,
            p=min(1.0, 2 * min(d1, d2)),
            placebo_p=min(
                1.0,
                2
                * min(
                    both(a + b, [1, -1, 1] * 2 + [-1, -1]), both(a + b, [-1, 1, -1] * 2 + [1, 1])
                ),
            ),
        )
    )
bh(outc)
bh(outc, "placebo_p", "placebo_q")
save("ibd_joint.tsv", outc)
print("joint", [(x["program"], round(x["q"], 4)) for x in outc if x["q"] < 0.1])
ibd = []
for k, j in [("A16", "A4"), ("A258", "A257")]:
    ids = [i for i, z in enumerate(m[k,]) if z["arm"] == "case"]
    ix = [
        next(
            u
            for u, v in enumerate(m[k,])
            if v["pair"] == m[k,][i]["pair"] and v["arm"] == "control"
        )
        for i in ids
    ]
    ref = [i for i, z in enumerate(m[j,]) if z["arm"] == "control"]
    cv = score(j)[1]
    for p, y in score(k)[1].items():
        h = cv[p][ref]
        for res in ("0", "1"):
            mask = [T[k, m[k,][i]["pair"]] == res for i in ids]
            b = y[ix][mask]
            a = y[ids][mask]
            for label, x, w in [("L0-H", b, h), ("Lt-H", a, h), ("Lt-L0", a - b, None)]:
                ibd.append(
                    dict(
                        model=k,
                        program=p,
                        response=res,
                        contrast=label,
                        n=len(a),
                        n_ref=len(h),
                        **test(x, w),
                    )
                )
bh(ibd, n=12 * len(G))
save("ibd_response.tsv", ibd)


def hc3(y, D):
    J = np.linalg.pinv(D)
    b = J @ y
    h = (D * J.T).sum(1)
    df = len(y) - D.shape[1]
    assert np.linalg.matrix_rank(D) == D.shape[1] and h.max() < 1.0
    se = np.linalg.norm((y - D @ b) * J[1] / (1 - h))
    w = t.ppf(0.975, df) * se
    return dict(effect=b[1], lo=b[1] - w, hi=b[1] + w, se=se, p=2 * t.sf(abs(b[1]) / se, df))


qc = {z["sample_id"]: z for z in read("../../discovery_cohort/results/RA_tx/sample_qc.tsv")}
samples = {
    z["sample_id"]: z
    for z in read("../../discovery_cohort/design/samples.tsv")
    if z["job"] == "RA_tx"
}
ra = []
auds = []
for k in ["A12", "A13"]:
    ids = [
        i for i, z in enumerate(m[k,]) if z["arm"] == "control" and T[k, z["pair"]] in ["1", "0"]
    ]
    subjects = [m[k,][i] for i in ids]
    tr = np.array([float(T[k, r["pair"]]) for r in subjects])
    lib = np.array([float(qc[r["sid"]]["library_total"]) for r in subjects])
    base = np.array([float(samples[r["sid"]]["das28"]) for r in subjects])
    for sub in [1, 0]:
        auds.append(
            dict(
                model=k,
                response=sub,
                n=sum(tr == sub),
                median_library=np.median(lib[tr == sub]),
                mean_baseline_das28=np.mean(base[tr == sub]),
            )
        )
    D = np.c_[np.ones(len(ids)), tr, np.log(lib), base]
    for p, y in score(k)[1].items():
        old = response[k, p, "baseline"]
        ra.append(
            dict(
                model=k,
                program=p,
                n_response=old["n_response"],
                n_noresponse=old["n_noresponse"],
                raw_delta=old["effect"],
                raw_q=old["q"],
                **hc3(y[ids], D),
            )
        )
bh(ra, n=2 * len(G))
save("ra_baseline.tsv", ra)
save("ra_qc.tsv", auds)
print(
    "RA",
    Counter(x["model"] for x in ra if float(x["raw_q"]) < 0.05),
    Counter(x["model"] for x in ra if x["q"] < 0.05),
)
# Two-sided partial conjunction over at least two distinct RA synovial treatment studies.
repl = []
for p in G:
    l = [
        [E.get((k, p)) for k in idlist] for idlist in (["A12", "A13"], ["A105"], ["A890"], ["A893"])
    ]

    def pc(d):
        v = [
            min(
                [
                    min(
                        1.0,
                        len(b)
                        * (
                            float(x["p"]) / 2
                            if float(x["effect"]) * d > 0
                            else 1 - float(x["p"]) / 2
                        ),
                    )
                    for x in b
                    if x is not None
                ]
                or [1]
            )
            for b in l
        ]
        return min(1, sorted(v)[1] * 3)

    hi, lo = pc(1), pc(-1)
    repl.append(
        dict(
            program=p,
            direction="up" if hi < lo else "down" if lo < hi else "none",
            p=min(1.0, 2 * min(hi, lo)),
        )
    )
bh(repl)
save("ra_repeated.tsv", repl)
print("RA repeat", [(x["program"], x["q"]) for x in repl if x["q"] < 0.05])
s = {
    (r["series"], r["program"], r["criterion"]): r
    for r in read("mp_reference_switch.tsv" if new else "reference_switch.tsv")
}
rr = []
for day in [84]:
    for p in G:
        for crit in ["Lt<=N0 and Lt>Nt", "strict_cross_reference"]:
            x, y = [
                s.get(("GSE201827_" + drug + "_" + str(day), p, crit))
                for drug in ["Secukinumab", "Placebo"]
            ]
            if not x or not y:
                continue
            a, b, c, d = int(x["n_switch"]), int(x["n"]), int(y["n_switch"]), int(y["n"])
            rr.append(
                dict(
                    program=p,
                    day=day,
                    criterion=crit,
                    tx_yes=a,
                    tx_all=b,
                    placebo_yes=c,
                    placebo_all=d,
                    difference=a / b - c / d,
                    p=fisher_exact([[a, b - a], [c, d - c]]).pvalue,
                )
            )
bh(rr, n=2 * len(G))
save("controlled_switch.tsv", rr)
print(
    "switch",
    [
        (r["program"], r["day"], r["tx_yes"], r["placebo_yes"], r["q"])
        for r in rr
        if r["q"] < 0.05 and "Lt<=" in r["criterion"]
    ][:12],
)
