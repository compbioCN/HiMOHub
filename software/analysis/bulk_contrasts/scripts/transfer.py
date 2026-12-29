from synthesis import *
from scipy.stats import norm


def pc(a, k):
    return min(1, (len(a) - k + 1) * sorted(a)[k - 1]) if len(a) >= k else 1.0


def pairp(a, s):
    return pc(
        [float(r["p"]) / 2 if float(r["effect"]) * s > 0 else 1 - float(r["p"]) / 2 for r in a], 2
    )


v = [
    x
    for x in rd("atlas/representatives.tsv")
    if x["design"] == "case_ref" and not x["disease_id"].startswith("08.")
]
v = [min(l, key=order) for l in groups(v, "block", "program").values()]


def fam(t):
    for n, a in {
        "Gut": "Colon Ileum Rectum Intestine_unspecified",
        "Circulation": "Blood PBMC Leukocytes",
        "Airway": "Airway_epithelium Bronchus Nose Lung Sputum",
        "Renal": "Glomerulus Tubulointerstitium Kidney",
        "CNS": "White_matter Cortex",
    }.items():
        if t in a.split():
            return n
    return t


def signed(z):
    return min(1.0, 2 * min(z)), 1 if z[0] < z[1] else -1


out = []
test = []
br = []
for v1 in programs:
    A = [x for x in v if x["program"] == v1]
    D = []
    for (di, co), rows in groups(A, "disease_id", "compartment").items():
        if len(rows) < 2:
            continue
        z = [pairp(rows, s) for s in (1, -1)]
        D.append(
            dict(
                program=v1,
                disease_id=di,
                site=co,
                family=fam(co),
                plus=z[0],
                minus=z[1],
                k=len(rows),
                n=sum(int(r["n1"]) + int(r["n0"]) for r in rows),
                idx=",".join(x["idx"] for x in rows),
            )
        )

    def select(A):
        return [
            max(l, key=lambda t: (t["k"], t["n"], t["site"]))
            for l in groups(A, "disease_id").values()
        ]

    D = select(D)
    out += D
    for f in ["all"] + sorted(set(r["family"] for r in D)):
        g = [x for x in D if x["family"] != f]
        by = groups(g, "family")
        u = [pc([r[s] for r in g], 3) for s in ("plus", "minus")]
        z = [
            pc([pc([r[s] for r in y], 2) for y in by.values() if len(y) >= 2], 3)
            for s in ("plus", "minus")
        ]
        b, h = signed(u)
        p, sign = signed(z)
        test.append(
            dict(
                program=v1,
                exclude=f,
                n_disease=len(g),
                families2=sum(len(y) >= 2 for y in by.values()),
                p3=b,
                dir3=h,
                p=p,
                direction=sign,
            )
        )
    for (f,), a in groups(D, "family").items():
        if len(a) < 2:
            continue
        u = [pc([r[s] for r in a], 2) for s in ("plus", "minus")]
        b, h = signed(u)
        br.append(
            dict(
                program=v1,
                family=f,
                k=len(a),
                p=b,
                direction=h,
                diseases=",".join(x["disease_id"] for x in a),
            )
        )
for A in [[x for x in test if x["exclude"] == "all"], [x for x in test if x["exclude"] != "all"]]:
    adjust(A)
    adjust(A, "p3", "q3")
adjust(br)
save("atlas/shared.tsv", test)
save("atlas/shared_sites.tsv", out)
save("atlas/families.tsv", br)
print("family evidence", [(r["program"], r["family"], r["direction"]) for r in br if r["q"] < 0.05])
for r in test:
    if r["exclude"] == "all":
        print(
            r["program"], r["n_disease"], r["families2"], "3dx=%.3g 3x2dx=%.3g" % (r["q3"], r["q"])
        )
# transfer to oral comparison and local controls; axis refit excludes entire disease / all shared records
ds = {r["idx"]: r for r in rd("atlas/contrasts.tsv")}
strata = list(rd("atlas/strata.tsv"))
Z = groups(rd("atlas/profiles.tsv.gz"), "idx")
M = groups(rd(tmp / "model_units.tsv"), "idx")
g = list(programs)


def arr(k):
    q = {
        (x["arm"], dig(ds[k]["project"] + "|" + (x["pair"] or x["patient"] or x["sample"]))): x
        for x in M[k,]
    }
    z = Z[k,]
    S = [q[x["arm"], x["unit_id"]] for x in z]
    A = np.array([[float(x[j]) for j in g] for x in z])
    return S, A


a = np.array([[float(r[p]) for p in g] for r in rd("atlas/axes.tsv")]).T
ref = []
transfer = []
mean = []
valid = []
for r in strata:
    if r["split"] == "train":
        S, X = arr(r["idx"])
        X = X[: int(r["n1"])]
        X = X - X.mean(1)[:, None]
        ref.append((r, X.mean(0), X.T @ X / len(X)))
for dx in sorted(set(r["disease_id"] for r in ds.values())):
    blocked = {r["block"] for r in ds.values() if r["disease_id"] == dx}
    use = [(m, c) for r, m, c in ref if r["block"] not in blocked]
    if not dx.startswith("08."):
        y = np.mean([m for m, c in use], axis=0)
        C = np.mean([c for m, c in use], axis=0) - np.outer(y, y)
        _, L = np.linalg.eigh(C)
        L = L[:, ::-1][:, :4]
        L *= np.sign((L * a).sum(0))
    else:
        L = a
    for j in range(4):
        valid.append(
            dict(disease_id=dx, axis=j + 1, cosine=L[:, j] @ a[:, j], **dict(zip(g, L[:, j])))
        )
    for r in ds.values():
        if (
            r["disease_id"] != dx
            or r["compartment"] == "unpooled"
            or r["design"] not in ("case_ref", "local")
            or r["n_program"] != "8"
        ):
            continue
        k = r["idx"]
        S, X = arr(k)
        vv = np.c_[X.mean(1), (X - X.mean(1)[:, None]) @ L]
        B, se, df = model(vv, S, r["covariates"])
        for j, name in enumerate(["activity", "axis1", "axis2", "axis3", "axis4"]):
            transfer.append(
                dict(
                    idx=k,
                    block=r["block"],
                    design=r["design"],
                    disease_id=dx,
                    site=r["compartment"],
                    axis=name,
                    n1=r["n1"],
                    n0=r["n0"],
                    contrast=r["contrast"],
                    **ci(B[j], se[j], df),
                )
            )
adjust(transfer)
for key, h in groups(transfer, "design", "disease_id", "site", "axis").items():
    u = [min(q, key=order) for q in groups(h, "block").values()]
    if len(u) < 2:
        continue
    b, sg = partial(u)
    mean.append(
        dict(
            zip(("design", "disease_id", "site", "axis"), key),
            k=len(u),
            indices=",".join(z["idx"] for z in u),
            **meta(u),
            rep_p=b,
            direction=sg,
        )
    )
adjust(mean)
adjust(mean, "rep_p", "rep_q")
save("atlas/axis_loadings.tsv", valid)
save("atlas/axis_effects.tsv", transfer)
save("atlas/axis_meta.tsv", mean)
print(
    "axes",
    [
        (r["disease_id"], r["site"], r["axis"], round(float(r["effect"]), 2))
        for r in mean
        if r["q"] < 0.05 and r["rep_q"] < 0.05 and r["design"] == "case_ref"
    ],
)
