from common import *

results = []
audit = []
prior = [
    r
    for r in read(B / "multi/evidence.tsv.gz")
    if r["gene"] == "ROBO2" and r["feature"] == "SL007680"
]
for g, sample, comparisons in [
    ("GSE317366", "ibd", [("CD", "non-IBD"), ("UC", "non-IBD"), ("CD", "UC")]),
    (
        "GSE197546",
        "sjia",
        [(k, "Controls") for k in ("Active sJIA, no MAS", "Inactive sJIA", "sJIA-LD")],
    ),
]:
    ann = [r for r in read(B / "multi/somascan_annotation.tsv") if r["project"] == g]
    (row,) = [r for r in ann if r["gene"] == "ROBO2"]
    probe = row["feature"]
    assert probe == "SL007680" and row["uniprot"] == "Q9HCK4"
    samples, meta, signals = geo(g, {r["feature"] for r in ann})
    u = list(read(B / "multi" / (sample + "_specimens.tsv")))
    assert len(signals) == len(ann) and len(set(r["gsm"] for r in u)) == len(u)
    y = np.log2(signals[probe])
    other = np.stack(
        [np.log2(signals[r["feature"]]) for r in ann if r["gene"] and r["gene"] != "ROBO2"]
    )
    assert np.isfinite(y).all() and np.isfinite(other).all()
    center = np.median(other - np.median(other, axis=1)[:, None], axis=0)
    # Leverage of global shifts and of inflammation-related proteins on serum signal.
    cov0 = []
    for target in ["CRP", "ALB"]:
        ids = [r["feature"] for r in ann if r["gene"] == target]
        if len(ids) == 1:
            cov0.append((target, np.log2(signals[ids[0]])))
    audit.append(
        dict(
            project=g,
            platform=row["platform"],
            feature=probe,
            uniprot=row["uniprot"],
            samples=len(samples),
            retained=len(u),
            unique_people=len({r["subject"] for r in u}),
            named_reference_probes=len(other),
            available_covariates=",".join(z for z, _ in cov0),
        )
    )
    for case, control in comparisons:
        d = [r for r in u if r["arm"] in [case, control]]
        assert len(d) == len({r["subject"] for r in d})
        i = [samples.index(r["gsm"]) for r in d]
        m = [meta[r["gsm"]] for r in d]
        x = np.array([r["arm"] == case for r in d])
        adj = (
            []
            if sample == "ibd"
            else [
                [float(r["age(year)"]) for r in m],
                [r["sex"].upper() == "F" for r in m],
                [r["hospital"] == "NIH" for r in m],
            ]
        )
        if sample == "sjia":
            assert all(r["sample quality hemolysis score"] == "0" for r in m)
        for test, added in [("base", None), ("median_shift", center), *cov0]:
            v = y[i]
            c = adj + ([] if added is None else [added[i]])
            rec = dict(
                dataset=g,
                test=test,
                group1=case,
                group0=control,
                n1=x.sum(),
                n0=(~x).sum(),
                median1=np.median(v[x]),
                median0=np.median(v[~x]),
                **fit(v, x, *c),
            )
            if test == "base" and control != "UC":
                (old,) = [
                    r
                    for r in prior
                    if r["project"] == "GEO/" + g
                    and np.isclose(float(r["effect"]), rec["effect"], atol=1e-8)
                ]
                rec.update(original_panel_fdr=old["fdr"], source_contrast=old["contrast"])
            results.append(rec)
for choice in [True, False]:
    adjust([r for r in results if (r["test"] == "base") == choice])
save("serum.tsv", results)
save("serum_audit.tsv", audit)
