"""Direct same-study, same-biospecimen references only."""

from common import *
from functools import lru_cache


@lru_cache(None)
def val(k):
    return score(k)[:2]


results = []
switch = []
details = []
design = []
pairs = []
healthy = []


def evaluate(
    key, project, disease_id, drug, visit, design_type, gs, idx, ref_ids, ref_type, scope, link
):
    cc, signal = val(gs)
    ll = sorted(idx)
    n = len(ll)
    if n < 3:
        return
    assert (
        len(set(v["L0"] for v in idx.values())) == n
        and len(set(v["Lt"] for v in idx.values())) == n
    )
    assert set(ref_ids).isdisjoint({q for z in idx.values() for q in z.values()})
    assert all(set(v) == set(idx[ll[0]]) for v in idx.values())

    def indices(g):
        return [cc.index(idx[w][g]) for w in ll]

    iz = {g: indices(g) for g in idx[ll[0]]}
    ih = [cc.index(u) for u in ref_ids]
    role = "placebo" if drug.lower() == "placebo" else "active"
    s = dict(
        series=key,
        project=project,
        disease_id=disease_id,
        drug=drug,
        visit=visit,
        role=role,
        design=design_type,
        reference=ref_type,
        n=n,
        n_ref=len(ih),
        matrix=gs,
        scope=scope,
        linked_model=link,
    )
    design.append(s)
    pairs.extend(
        dict(series=key, pair=w, **{j: idx[w].get(j, "") for j in ("L0", "Lt", "N0", "Nt")})
        for w in ll
    )
    healthy.extend(dict(series=key, reference=ref_type, sample=u) for u in ref_ids)
    for p, y in signal.items():
        mat = {g: y[i] for g, i in iz.items()}
        base = mat["L0"]
        end = mat["Lt"]
        delta = end - base
        h = y[ih] if ih else None
        s0 = dict(**s, program=p)

        def cmp(name, a, b=None):
            results.append(
                dict(
                    **s0,
                    contrast=name,
                    mean_a=a.mean(),
                    mean_b="" if b is None else b.mean(),
                    **test(a, b),
                )
            )

        def rev(name, hit):
            yes = sum(hit)
            switch.append(
                dict(
                    **s0,
                    criterion=name,
                    n_switch=yes,
                    fraction=yes / n,
                    lo=beta.ppf(0.025, yes, n - yes + 1) if yes else 0.0,
                    hi=beta.ppf(0.975, yes + 1, n - yes) if yes < n else 1.0,
                )
            )

        cmp("Lt-L0", delta)
        if h is not None:
            cmp("L0-H", base, h)
            cmp("Lt-H", end, h)
        if "N0" in mat:
            b = mat["N0"]
            cmp("L0-N0", base - b)
            cmp("Lt-N0", end - b)
            if h is not None:
                rev("Lt<=N0 and Lt>median_H", (end <= b) & (end > np.median(h)))
            if "Nt" in mat:
                e = mat["Nt"]
                cmp("Lt-Nt", end - e)
                cmp("Nt-N0", e - b)
                cmp("d(L-N)", delta - (e - b))
                rev("Lt<=N0 and Lt>Nt", (end <= b) & (end > e))
                rev("Lt>N0 and Lt<=Nt", (end > b) & (end <= e))
                rev("strict_cross_reference", (end - b) * (end - e) < 0)
        for i, w in enumerate(ll):
            details.append(
                dict(
                    series=key,
                    pair=w,
                    program=p,
                    L0=base[i],
                    Lt=end[i],
                    N0=mat["N0"][i] if "N0" in mat else "",
                    Nt=mat["Nt"][i] if "Nt" in mat else "",
                    ref_median=np.median(h) if h is not None else "",
                )
            )


def paired(k):
    a = {v["pair"]: v["sid"] for v in m[k,] if v["arm"] == "case"}
    b = {v["pair"]: v["sid"] for v in m[k,] if v["arm"] == "control"}
    assert a.keys() == b.keys()
    return {i: dict(L0=b[i], Lt=a[i]) for i in a}


for k, v, rtype, nref in [
    ("A15", "A4", "healthy", 21),
    ("A16", "A4", "healthy", 21),
    ("A258", "A257", "non_IBD", 26),
    ("A259", "A257", "non_IBD", 26),
    ("A833", "XA833", "normal_label", 14),
    ("A834", "XA833", "normal_label", 14),
    ("A852", "XA852", "healthy_unmatched_stratum", 22),
    ("A853", "XA852", "healthy_unmatched_stratum", 22),
    ("A1001", "XA1001", "healthy", 8),
]:
    a = M[k]
    idx = paired(k)
    t = meta(k)
    ss, orig = val(k)
    vv, aux = val(v)
    assert readrank(k)[0] == readrank(v)[0]
    if v in ["A4", "A257"]:
        h = [x["sid"] for x in m[v,] if x["arm"] == "control"]
        repl = {x: x for x in vv}
    else:
        repl = {sid: z["title"] if v == "XA833" else sid for sid, z in t.items()}
        h = [
            repl[sid]
            for sid, z in t.items()
            if z["disease_raw"].lower() in ["healthy", "normal", "control"]
        ]
        if v == "XA833":
            idx = {i: {j: repl[y] for j, y in u.items()} for i, u in idx.items()}
    assert len(h) == nref
    ids = [x for x in ss if x in repl]
    ix = [ss.index(x) for x in ids]
    jx = [vv.index(repl[x]) for x in ids]
    assert len(ids) >= len(idx)
    for p, y in orig.items():
        assert np.allclose(y[ix], aux[p][jx]), (k, v, p)
    if v in ["A4", "A257"]:
        v = "Merged" + k
        cc = ss + h
        sy = {p: np.r_[y, aux[p][[vv.index(x) for x in h]]] for p, y in orig.items()}
        old = val

        def val(kk, k=v, result=(cc, sy), parent=old):
            return result if kk == k else parent(kk)

    evaluate(
        k,
        a["project"],
        a["disease_id"],
        a["drug"],
        a["visit"],
        "same_tissue",
        v,
        idx,
        h,
        rtype,
        "complete_longitudinal",
        k,
    )
# Same-person AD, with all four biopsies or baseline only
id_meta = meta("A823")
for (drug,), sub in group(read(prev / "extra_ad_members.tsv"), "drug").items():
    d = defaultdict(dict)
    for z in sub:
        key = "L" if z["region"] == "AL" else "N"
        for n, time in [("before", "0"), ("after", "t")]:
            d[z["subject"]][key + time] = id_meta[z[n]]["title"]
    for mode, required in [
        ("four_biopsies", {"L0", "Lt", "N0", "Nt"}),
        ("lesion_pairs", {"L0", "Lt"}),
    ]:
        idx = {w: {u: x[u] for u in sorted(required)} for w, x in d.items() if required <= x.keys()}
        evaluate(
            "A823_" + drug + "_" + mode,
            "GEO/GSE157194",
            "06.02",
            drug,
            "month 3",
            "AD",
            "XA823",
            idx,
            [],
            "own_nonlesion" if len(required) == 4 else "baseline_only",
            mode,
            "",
        )
qc = list(read("../../assay_comparisons/bulk/sample_qc.tsv"))
for k in ["B99", "B101", "B103"]:
    a = M[k]
    b = a["contrast"].replace("_W2", "_BL")
    pairs0 = group([x for x in qc if x["contrast"] == b], "pair")
    get = {
        next(x["sample_id"] for x in w if x["arm"] == "case"): next(
            x["sample_id"] for x in w if x["arm"] == "control"
        )
        for w in pairs0.values()
    }
    idx = {w: dict(**v, N0=get[v["L0"]]) for w, v in paired(k).items() if v["L0"] in get}
    evaluate(
        k,
        a["project"],
        a["disease_id"],
        a["drug"],
        a["visit"],
        "AD",
        "XB99",
        idx,
        [],
        "own_nonlesion",
        "three_biopsies",
        k,
    )
# Independent recalculation for longitudinal skin studies under program transfer definitions.
skin = list(read(program_transfer / "skin/scores.tsv"))
for ds in derm:
    rows = [r for r in skin if r["source"] == ds]
    h = [r["sample"] for r in rows if r["site"] == "H"]
    by = {r["sample"]: r for r in rows}
    if not new:
        cols, v = val("D" + ds)
        for p in ["SK1", "SK2", "SK3", "SK4"]:
            if p in v:
                assert np.allclose(v[p], [float(by[x][p]) for x in cols], atol=1e-4), ds
    for (drug,), a in group([z for z in rows if z["site"] != "H"], "arm").items():
        for day in sorted({z["day"] for z in a if z["day"] != "0"}, key=int):
            if ds == "201827" and drug == "Placebo" and day == "364":
                continue
            idx = defaultdict(dict)
            for z in a:
                if z["day"] not in ["0", day]:
                    continue
                site = "L" if z["site"] == "S" else z["site"]
                j = site + ("t" if z["day"] == day else "0")
                assert j not in idx[z["person"]]
                idx[z["person"]][j] = z["sample"]
            req = {"L0", "Lt"}
            if ds != "178228":
                req.add("N0")
            if ds == "201827":
                req.add("Nt")
            use = {w: {i: b[i] for i in sorted(req)} for w, b in idx.items() if req <= b.keys()}
            ref = (
                "own_nonlesion+healthy"
                if h
                else "own_nonlesion"
                if "N0" in req
                else "baseline_only"
            )
            evaluate(
                "GSE" + ds + "_" + drug.replace(" ", "_") + "_" + day,
                "GEO/GSE" + ds,
                "06.01",
                drug,
                "day " + day,
                "PsO",
                "D" + ds,
                use,
                h,
                ref,
                "skin_reprojection",
                "",
            )
bh(results)
bh(switch)
save("recovery.tsv", results)
save("reference_switch.tsv", switch)
save("series.tsv", design)
save("series_pairs.tsv", pairs)
save("reference_samples.tsv", healthy)
save("recovery_scores.tsv.gz", details)
print(len(design), len(results), len(switch))
