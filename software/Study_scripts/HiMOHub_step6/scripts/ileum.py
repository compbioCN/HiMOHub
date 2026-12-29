"""Pre-existing external tissue arrays, frozen gene lists. Not counted as new single-cell cohorts."""

from transfer import *

sys.path.insert(0, str(here / "epithelium"))
import common as e

os.chdir(here)
programs = [k for k in G if k[0] == "I"]
a = list(read(F / "bulk/array_map.tsv.gz"))
s = list(read(B / "bulk/membership.tsv"))
coverage = []
rows = []
scores = []
bench = []
for ds, plat in [("GSE112366", "GPL13158"), ("GSE75214", "GPL6244")]:
    z = group([r for r in a if r["platform"] == plat], "feature")
    d = {
        k[0]: v[0]["symbol"]
        for k, v in z.items()
        if len(set(t["symbol"] for t in v)) == 1 and v[0]["symbol"]
    }
    ids, meta, data = e.geo(ds, set(d))
    mapping = defaultdict(list)
    for p in data:
        if np.isfinite(data[p]).all():
            mapping[d[p]].append(p)
    genes = sorted(mapping)
    ix = {x: i for i, x in enumerate(genes)}
    Y = np.array([np.mean([data[p] for p in mapping[x]], axis=0) for x in genes])
    R = (rankdata(Y, axis=0) - 0.5) * 100 / len(genes)
    print(ds, len(genes), R.shape)

    def arm(k, g="case"):
        return [r["sample_id"] for r in s if r["contrast"] == ds + "__" + k and r["arm"] == g]

    def run(k, tag, aa, bb, fun, raw):
        assert not set(aa) & set(bb)
        D = np.c_[np.ones(len(aa + bb)), [1] * len(aa) + [0] * len(bb)]
        res = fit(D)(fun(aa + bb))
        rows.append(
            dict(
                program=k,
                source=ds,
                contrast=tag,
                n1=len(aa),
                n0=len(bb),
                **res,
                log_intensity=fit(D)(raw(aa + bb))["beta"],
            )
        )

    for k in programs:
        ii = [ix[x] for x in G[k] if x in ix]
        coverage.append(
            dict(
                source=ds,
                program=k,
                mapped=len(ii),
                background=len(genes),
                missing="|".join(x for x in G[k] if x not in ix),
            )
        )
        if len(ii) < 24:
            continue
        v = R[ii].mean(0)
        raw = Y[ii].mean(0)

        def getr(q):
            return v[[ids.index(u) for u in q]]

        def getl(q):
            return raw[[ids.index(u) for u in q]]

        if ds == "GSE75214":
            ref0 = arm("CD_ileum_active", "control")
            assert ref0 == arm("CD_ileum_inactive", "control")
            mid = arm("CD_ileum_inactive")
            hi = arm("CD_ileum_active")
        else:
            ref0 = arm("baseline_CD", "control")
            base = arm("baseline_CD")
            key = "ileum ses-cd score"
            mid = [x for x in base if meta[x][key] == "0"]
            hi = [x for x in base if meta[x][key] != "." and float(meta[x][key]) > 0]
            assert list(map(len, [ref0, mid, hi])) == [26, 34, 67]
            paired = {}
            arms = []
            for tr in ("Ust", "Pbo"):
                arm0 = arm(tr + "_week8", "control")
                arms.append(arm0)
                a8 = {meta[y]["subject"]: y for y in arm(tr + "_week8")}
                for x in arm0:
                    y = a8[meta[x]["subject"]]
                    assert (
                        meta[x]["visit"] == "I-WK0"
                        and meta[y]["visit"] == "I-WK8"
                        and x in base
                        and meta[x]["treatment_induction"] == meta[y]["treatment_induction"] == tr
                    )
                    paired[x] = y
            assert len(paired) == 106 and len(set(paired.values())) == 106
            run(
                k,
                "delta8_Ust_vs_Pbo",
                *arms,
                lambda q: getr([paired[x] for x in q]) - getr(q),
                lambda q: getl([paired[x] for x in q]) - getl(q),
            )
        if k in ("IR_Epithelial_05", "IM_Epithelial_04"):
            extra = []
            if ds == "GSE112366":
                sel = lambda q: [
                    x for x in q if meta[x]["gi involvement"] in {"Ileum and colon", "Ileum only"}
                ]
                extra = [
                    ("ileal_low_vs_ref", sel(mid), ref0),
                    ("ileal_high_vs_low", sel(hi), sel(mid)),
                ]
            for tag, aa, bb in [
                ("low_vs_ref", mid, ref0),
                ("high_vs_ref", hi, ref0),
                ("high_vs_low", hi, mid),
                *extra,
            ]:
                idx = [ids.index(x) for x in aa + bb]
                arm1 = np.array([1] * len(aa) + [0] * len(bb))
                D1 = np.c_[np.ones(len(arm1)), arm1]
                marker = R[ix["DUOX2"], idx]
                for test, genes0 in [
                    ("all", set(G[k])),
                    ("single", {"DUOX2"}),
                    ("without_DUOX2", set(G[k]) - {"DUOX2"}),
                    (
                        "unique",
                        set(G[k])
                        - set(G["IM_Epithelial_04" if k.startswith("IR") else "IR_Epithelial_05"]),
                    ),
                    ("adjusted_for_DUOX2", set(G[k]) - {"DUOX2"}),
                ]:
                    if test == "single" and not k.startswith("IR"):
                        continue
                    gi = [ix[x] for x in sorted(genes0) if x in ix]
                    signal = R[gi].mean(0)[idx]
                    mod = np.c_[D1, marker] if test == "adjusted_for_DUOX2" else D1
                    bench.append(
                        dict(
                            program=k if test != "single" else "DUOX2",
                            source=ds,
                            contrast=tag,
                            test=test,
                            n1=len(aa),
                            n0=len(bb),
                            genes_n=len(gi),
                            **fit(mod)(signal),
                        )
                    )
        for tag, g in [
            ("reference", ref0),
            ("inactive" if ds == "GSE75214" else "SES0", mid),
            ("active" if ds == "GSE75214" else "SESpositive", hi),
        ]:
            for x in g:
                scores.append(dict(program=k, source=ds, group=tag, sample=x, score=getr([x])[0]))
        for tag, c, b in [
            ("low_vs_ref", mid, ref0),
            ("high_vs_ref", hi, ref0),
            ("high_vs_low", hi, mid),
        ]:
            run(k, tag, c, b, getr, getl)
adjust(rows)
save("atlas/ileum_coverage.tsv", coverage)
save("atlas/ileum.tsv", rows)
save("atlas/ileum_scores.tsv.gz", scores)
out = []
for (k, tag), rr in group(rows, "program", "contrast").items():
    if tag.startswith("delta"):
        continue
    both = len(rr) == 2 and rr[0]["beta"] * rr[1]["beta"] > 0
    out.append(
        dict(
            program=k,
            contrast=tag,
            k=len(rr),
            direction=("up" if rr[0]["beta"] > 0 else "down") if both else "mixed_or_missing",
            p=max(z["p"] for z in rr) if both else 1,
        )
    )
adjust(out)
save("atlas/ileum_joint.tsv", out)

adjust(bench)
save("atlas/duox2_check.tsv", bench)
