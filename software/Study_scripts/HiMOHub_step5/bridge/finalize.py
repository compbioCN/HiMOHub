from bc import *


def sig(r, k="q"):
    return r.get(k, "") != "" and float(r[k]) < 0.05


def check(a, k="q"):
    a = [r for r in a if r.get("p", "") != ""]
    z = sorted([(float(r["p"]), float(r[k])) for r in a])
    p, q = np.array(z).T
    est = np.minimum.accumulate((p * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    np.testing.assert_allclose(est, q, atol=1e-9, rtol=1e-8)
    return [len(q), sum(q < 0.05)]


models = {r["key"]: r for r in rows("models.tsv")}
a = list(rows("all.tsv.gz"))
sets = defaultdict(list)
for v in a:
    vals = list(map(float, v["effects"].split("|")))
    ps = list(map(float, v["p_raw"].split("|")))
    assert all(j in models for j in v["models"].split("|"))
    assert abs(float(v["p"]) - (max(ps) if max(vals) * min(vals) > 0 else 1)) < 1e-10
    sets[v["family"]].append(v)
qa = {
    "models": len(models),
    "all": check(a, "q_all"),
    "families": {k: check(v) for k, v in sets.items()},
    "saliva": check(list(rows("saliva_specificity.tsv"))),
}
assert len(a) == sum(int(r["n_tests"]) for r in rows("summary.tsv"))
write("hits.tsv", [r for r in a if sig(r)])
del a, sets
lp = list(rows("lipid_classes.tsv"))
qa["lipids"] = {
    k: check([r for r in lp if r["run"] == k]) for k in ("equal_label", "all_peaks", "centered")
}
meta = {(v["model"], v["gene"]): v for v in rows("targets.tsv")}
cell = {r["lineage"]: r for r in rows(C / "composition.tsv") if r["contrast"] == "PD_gum"}
sal = {(r["case"], r["gene"]): r for r in rows("saliva_specificity.tsv") if r["gene"]}
gross = {r["gene"]: r for r in rows(B / "multi/saliva_concordance.tsv")}
spatial = {(r["gene"], r["lineage"]): r for r in rows("oral_neighborhood.tsv")}
paired = {
    (r["gene"], r["lineage"]): r for r in rows("focus.tsv") if r["family"] == "PD_cell_saliva"
}
report = []
for g in sorted(targets):
    for l in sorted(cell):
        m = cell[l]
        s = spatial[g, l]
        test = paired.get((g, l), {})
        r = dict(gene=g, focus=lab(g), lineage=l, cell_model="P" + m["id"])
        for role, key in dict(
            cell="P" + m["id"],
            bulk_1="P30",
            bulk_2="P32",
            sites="P33",
            aggressive="P437",
            chronic="P438",
            gingivitis="P439",
            month_1="P435",
            month_6="P436",
        ).items():
            x = meta.get((key, g), {})
            r[role + "_effect"] = x.get("effect", "")
            r[role + "_q"] = x.get("fdr", "")
        for name in ("Aggressive", "Chronic"):
            v = sal.get((name, g), {})
            r[name + "_vs_gingivitis"] = v.get("effect", "")
            r[name + "_vs_gingivitis_q"] = v.get("q", "")
        r.update(
            fraction_pp=m["fraction_effect"],
            fraction_q=m["fraction_q_primary"],
            fraction_matched_pp=m["matched_effect"],
            fraction_matched_q=m["matched_q"],
            cell_protein_q=test.get("q", ""),
            cell_protein_q_all=test.get("q_all", ""),
            previous_saliva_q=gross.get(g, {}).get("bh20", ""),
            eligible_slices=s["ffpe_disease_n"],
            median_partial_rho=s["median"],
            marker_consistency=s["descriptive_consistency"],
        )
        report.append(r)
write("oral_bridge.tsv", report)
idx = {r["gene"]: r for r in rows(C / "candidate_index.tsv")}
kid = {r["gene"]: r for r in rows(D / "integration/kidney.tsv") if sig(r)}
glom = [r for r in rows(C / "renal_focus.tsv") if r["case"] == "SLE"]
kv = {(r["gene"], r["region"], r["cell"]): r for r in glom}
rout = []
for g in kid:
    e = kid[g]
    for c in sorted({r["cell"] for r in glom}):
        h = kv[g, "glomerular", c]
        u = kv[g, "glom_minus_peri", c]
        rout.append(
            dict(
                gene=g,
                cell=c,
                bulk=e["bulk"],
                xenium=e["xenium"],
                dsp=e["dsp"],
                regional_joint_q=e["q"],
                new_model=h["id"],
                status=h["status"],
                n1=h["n1"],
                n0=h["n0"],
                effect=h["effect"],
                q=h["q"],
                fraction_pp=h["fraction_effect"],
                fraction_q=h["fraction_q"],
                region_interaction=u["effect"],
                interaction_q=u["q"],
                all_four_q05=h["all_q05_same_sign"],
                nonrenal_lineages=idx[g]["site_bh"],
            )
        )
write("renal_bridge.tsv", rout)
allfocus = list(rows("focus.tsv"))
prot = {"PD_cell_saliva", "CD_ileum_serum_olink", "CD_ileum_serum_soma", "RA_blood_plasma"}
sp = {"CD_ileum_colon_spatial", "SS_gland_immune_region", "AD_skin_paired", "COPD_lung_spatial"}
group = []
for g, v in sorted(idx.items()):
    s = [r for r in allfocus if r["gene"] == g]

    def match(families, hits=False):
        return "|".join(
            sorted({q["family"] for q in s if q["family"] in families and (not hits or sig(q))})
        )

    group.append(
        dict(
            gene=g,
            focus=v["focus"],
            cell_site_bh=v["site_bh"],
            confirmed_with_two_ileal_cohorts=v["confirmation_bh"],
            tested_spatial=match(sp),
            tested_protein=match(prot),
            protein_family_q05=match(prot, True),
            spatial_family_q05=match(sp, True),
            saliva_srm_chronic=int(("P438", g) in meta),
            oral_detected_slices=max(int(spatial[g, l]["ffpe_disease_n"]) for l in cell),
            kidney_joint_q=kid.get(g, {}).get("q", ""),
        )
    )
write("index.tsv", group)
qa.update(
    focus_unique=len(group),
    oral_bridge=len(report),
    renal_bridge=len(rout),
    oral_spots=sum(1 for _ in rows("oral_counts.tsv.gz")),
    oral_sections=len(set(r["gsm"] for r in rows("oral_scores.tsv.gz"))),
    protein_covered=sum(bool(v["tested_protein"]) for v in group),
    spatial_covered=sum(bool(v["tested_spatial"]) for v in group),
    status="passed",
)
assert (
    len(report) == 192 * 12
    and len(rout) == 12 * 32
    and len(group) == 115
    and qa["oral_spots"] == 2585
)
save("verification.json", qa)
print(qa)
