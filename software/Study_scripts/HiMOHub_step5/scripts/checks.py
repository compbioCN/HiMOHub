from synthesis import *

d = {x["idx"]: x for x in rd("atlas/contrasts.tsv")}
a = {(x["idx"], x["program"]): x for x in rd("atlas/effects.tsv")}
M = groups(rd(tmp / "model_units.tsv"), "idx")
P = groups(rd("atlas/profiles.tsv.gz"), "idx")
D = {(x["idx"], x["program"]): set(x["genes"].split(",")) for x in rd("atlas/coverage.tsv")}


def plate():
    s = M["406",]
    isok = {b for (b,), q in groups(s, "batch").items() if len(set(x["arm"] for x in q)) == 2}
    out = []
    for name, cov in [
        ("raw", "none"),
        ("plate", "batch"),
        ("mixed", "batch"),
        ("mixed_age", "age+batch"),
    ]:
        v = [
            x
            for x in s
            if not name.startswith("mixed")
            or (x["batch"] in isok and (name != "mixed_age" or x["age"]))
        ]
        m = {x["unit_id"]: x for x in P["406",]}
        for l in programs:
            if ("406", l) not in a:
                continue
            Y = np.array([[float(m[dig(d["406"]["project"] + "|" + x["sample"])][l])] for x in v])
            B, se, df = model(Y, v, cov)
            n = sum(x["arm"] == "case" for x in v)
            out.append(
                dict(idx=406, setting=name, program=l, n1=n, n0=len(v) - n, **ci(B[0], se[0], df))
            )
    return out


pla = plate()
save("atlas/plate.tsv", pla)
same = []
for l in programs:
    if ("288", l) not in a or ("290", l) not in a:
        continue
    x, y = a["290", l], a["288", l]
    b = float(x["effect"]) - float(y["effect"])
    s = float(x["se"]) + float(y["se"])
    same.append(
        dict(
            project="GEO/GSE126124",
            program=l,
            blood=x["effect"],
            colon=y["effect"],
            genes_equal=int(D["288", l] == D["290", l]),
            blood_minus_colon=b,
            upper_se=s,
            lo=b - 1.96 * s,
            hi=b + 1.96 * s,
        )
    )
save("atlas/same_project.tsv", same)
chk = []
for v in rd("atlas/tissue.tsv"):
    if (v["design"], v["disease_id"], v["tissue1"], v["tissue0"]) != (
        "case_ref",
        "02.02",
        "Blood",
        "Colon",
    ):
        continue
    l = v["program"]
    i = v["indices1"].split(",")
    j = v["indices0"].split(",")
    for mode in ["primary", "mixed", "mixed_age", "complete_genes", "min8"] + [
        "exclude_" + k for k in i + j
    ]:
        rows = []
        for arr in [i, j]:
            A = []
            for k in arr:
                if (
                    mode == "exclude_" + k
                    or (mode == "complete_genes" and len(D[k, l]) < len(programs[l]))
                    or (mode == "min8" and min(int(d[k]["n1"]), int(d[k]["n0"])) < 8)
                ):
                    continue
                A.append(
                    next(t for t in pla if t["setting"] == mode and t["program"] == l)
                    if k == "406" and mode.startswith("mixed")
                    else a[k, l]
                )
            rows.append(A)
        L, R = rows
        x = dict(
            program=l,
            mode=mode,
            k1=len(L),
            k0=len(R),
            blood="",
            colon="",
            effect="",
            se="",
            lo="",
            hi="",
            p="",
        )
        if min(len(L), len(R)) > 1:
            r, h = meta(L), meta(R)
            se = np.hypot(r["se"], h["se"])
            df = se**4 / (r["se"] ** 4 / (len(L) - 1) + h["se"] ** 4 / (len(R) - 1))
            x.update(blood=r["effect"], colon=h["effect"], **ci(r["effect"] - h["effect"], se, df))
            if mode == "primary":
                assert abs(float(v["effect"]) - x["effect"]) < 1e-8
        chk.append(x)
save("atlas/uc_sensitivity.tsv", chk)
# Fixed representatives. Absent disease evidence after exclusion receives p=1, constant denominators.
S = list(rd("atlas/shared_sites.tsv"))
s = []
for prog in programs:
    C = [r for r in S if r["program"] == prog]

    def pc(vals, k):
        return min(1, (len(vals) - k + 1) * sorted(vals)[k - 1]) if len(vals) >= k else 1.0

    for drop in sorted(set(k for x in C for k in x["idx"].split(","))):
        v = []
        w = []
        for sign in [1, -1]:
            F = defaultdict(list)
            for x in C:
                J = [a[k, prog] for k in x["idx"].split(",") if k != drop]
                z = [
                    float(q["p"]) / 2 if sign * float(q["effect"]) > 0 else 1 - float(q["p"]) / 2
                    for q in J
                ]
                F[x["family"]].append(pc(z, 2))
            v.append(pc([pc(r, 2) for r in F.values() if len(r) >= 2], 3))
            w.append(pc([t for r in F.values() for t in r], 3))
        s.append(
            dict(
                program=prog,
                dropped=drop,
                project=d[drop]["project"],
                p3=min(1, 2 * min(w)),
                p=min(1, 2 * min(v)),
            )
        )
save("atlas/shared_delete.tsv", s)
z = [
    dict(
        program=p[0], worst=max(x["p"] for x in v), worst3=max(x["p3"] for x in v), n_blocks=len(v)
    )
    for p, v in groups(s, "program").items()
]
adjust(z, "worst", "q")
adjust(z, "worst3", "q3")
save("atlas/shared_worst.tsv", z)
