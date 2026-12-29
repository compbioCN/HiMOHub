"""Array probes and available clinical controls. Confirm archived effects before testing new strata."""

from common import *

results = []
sensitivity = []
annot = list(read(F / "bulk/array_map.tsv.gz"))
audit = []
hist = {r["contrast"]: r for r in read("external_screen.tsv")}
members = list(read(B / "bulk/membership.tsv"))
for ds, platform in [("GSE112366", "GPL13158"), ("GSE75214", "GPL6244")]:
    ids = [r["feature"] for r in annot if r["platform"] == platform and r["symbol"] == "ROBO2"]
    assert len(ids) == (2 if ds == "GSE112366" else 1)
    assert len([r for r in annot if r["platform"] == platform and r["feature"] in ids]) == len(ids)
    s, m, signals = geo(ds, ids)
    assert set(signals) == set(ids)
    if len(ids) > 1:
        signals = {"probe_mean": np.mean(list(signals.values()), axis=0), **signals}

    def arm(name, group="case"):
        return [
            r["sample_id"]
            for r in members
            if r["contrast"] == ds + "__" + name and r["arm"] == group
        ]

    def check(tag):
        diff = np.mean(y(arm(tag))) - np.mean(y(arm(tag, "control")))
        target = float(hist[ds + "__" + tag]["effect"])
        assert np.isclose(diff, target, atol=1e-6), (tag, diff, target)

    def binary(test, g1, g0, val, scale="source_log", baseline=None):
        assert not set(g1) & set(g0) and len(g1) + len(g0) == len(set(g1 + g0))
        cov = [] if baseline is None else [baseline(g1 + g0)]
        results.append(
            dict(
                dataset=ds,
                probe=probe,
                test=test,
                scale=scale,
                n1=len(g1),
                n0=len(g0),
                **fit(val(g1 + g0), [1] * len(g1) + [0] * len(g0), *cov),
            )
        )

    for p, v in signals.items():
        probe = p
        y = lambda ids: np.array([v[s.index(q)] for q in ids])
        if ds == "GSE75214":
            act = arm("CD_ileum_active")
            rest = arm("CD_ileum_inactive")
            ref = arm("CD_ileum_active", "control")
            assert ref == arm("CD_ileum_inactive", "control")
            check("CD_ileum_active")
            check("CD_ileum_inactive")
            check("CD_colon_active")
            binary("active_vs_control_ileum", act, ref, y)
            binary("inactive_vs_control_ileum", rest, ref, y)
            binary("active_vs_inactive_ileum", act, rest, y)
            binary(
                "active_vs_control_colon",
                arm("CD_colon_active"),
                arm("CD_colon_active", "control"),
                y,
            )
            continue
        if probe == "probe_mean":
            for z in ["baseline_CD", "Ust_week8", "Pbo_week8"]:
                check(z)
        base = arm("baseline_CD")
        ctrl = arm("baseline_CD", "control")
        assert len(set(m[q]["subject"] for q in base + ctrl)) == len(base + ctrl)
        key = "ileum ses-cd score"
        loc = "gi involvement"
        yes = [q for q in base if m[q][loc] in {"Ileum and colon", "Ileum only"}]
        no = [q for q in base if m[q][loc] == "Colon only"]
        zero = [q for q in base if m[q][key] == "0"]
        positive = [q for q in base if m[q][key] != "." and float(m[q][key]) > 0]
        for tag, g1, g0 in [
            ("CD_vs_control", base, ctrl),
            ("ileum_involved_vs_control", yes, ctrl),
            ("colon_only_vs_control", no, ctrl),
            ("ileum_vs_colon_only", yes, no),
            ("SES0_vs_control", zero, ctrl),
            ("SESpositive_vs_control", positive, ctrl),
            ("SESpositive_vs_SES0", positive, zero),
        ]:
            binary(tag, g1, g0, y)
        # SES score and anatomical history code different clinical dimensions.
        z = [q for q in zero if q in yes]
        u = [q for q in positive if q in yes]
        for name, g1, g0 in [
            ("ileal_SES0_vs_control", z, ctrl),
            ("ileal_SESpos_vs_control", u, ctrl),
            ("ileal_SESpos_vs_SES0", u, z),
        ]:
            binary(name, g1, g0, y)
            sensitivity.append(results.pop())
        for keyname in [key, "ileummvilli_length"]:
            available = [q for q in base if m[q][keyname] != "."]
            x = np.array([float(m[q][keyname]) for q in available])
            results.append(
                dict(
                    dataset=ds,
                    probe=p,
                    test="per_SD_" + keyname,
                    scale="source_log_per_SD",
                    n1=len(x),
                    n0="",
                    **fit(y(available), (x - x.mean()) / np.std(x, ddof=1)),
                )
            )
        pairs = {}
        arms = {}
        for treatment in ["Ust", "Pbo"]:
            tag = treatment + "_week8"
            samples = arm(tag, "control")
            by_sub = {m[q]["subject"]: q for q in arm(tag)}
            assert len(samples) == len(by_sub)
            for q in samples:
                v8 = by_sub[m[q]["subject"]]
                assert q in base and m[q]["visit"] == "I-WK0" and m[v8]["visit"] == "I-WK8"
                assert m[q]["treatment_induction"] == m[v8]["treatment_induction"] == treatment
                pairs[q] = v8
            arms[treatment] = samples
        dy = lambda qs: y([pairs[q] for q in qs]) - y(qs)
        binary("wk8_change_Ust_vs_Pbo", arms["Ust"], arms["Pbo"], dy, "change_source_log")
        binary(
            "wk8_adjusted_Ust_vs_Pbo",
            arms["Ust"],
            arms["Pbo"],
            lambda qs: y([pairs[q] for q in qs]),
            "source_log_adjusted_for_baseline",
            y,
        )
        rx = "i-wk8 response"
        treated = [q for q in base if m[q]["treatment_induction"] == "Ust"]
        binary(
            "Ust_baseline_response_Y_vs_N",
            [q for q in treated if m[q][rx] == "Y"],
            [q for q in treated if m[q][rx] == "N"],
            y,
        )
        if p == "probe_mean":
            audit.append(
                dict(
                    dataset=ds,
                    probe1=ids[0],
                    probe2=ids[1],
                    population="induction_baseline_CD_and_controls",
                    n=len(base + ctrl),
                    pearson=np.corrcoef(
                        [
                            v[[s.index(x) for x in base + ctrl]]
                            for z, v in signals.items()
                            if z in ids
                        ]
                    )[0, 1],
                )
            )
adjust(results)
save("clinical.tsv", results)
save("probe_concordance.tsv", audit)

adjust(sensitivity)
save("clinical_ileal.tsv", sensitivity)
