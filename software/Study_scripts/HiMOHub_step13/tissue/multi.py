from source import *

fa = load("families").query("blocks>=3 and sex_flag==False")
gene_sets = {k: v.split("|") for k, v in zip(fa.family, fa.genes)}
A = base / "HiMOHub_phase3/multi"
B = base / "HiMOHub_phase3b/multi"
C = base / "HiMOHub_phase3_final/multi"
coh = []
m = read(A / "spatial_profiles.tsv")
for dx, key in [(6.01, "PsO-1"), (6.02, "AD")]:
    j = m[m.disease_id == dx]
    coh.append(
        (key, A / "spatial_sums.tsv.gz", "gene", j.profile, j.subject, j.tissue_status == "lesion")
    )
m = read(B / "skin_pairs.tsv")
for dx, key in [("PsO", "PsO-2"), ("PsA", "PsA")]:
    j = m[m.disease_group == dx]
    coh.append((key, B / "skin_counts.tsv.gz", "symbol", j.gsm, j.pair_id, j.arm == "Lesional"))
m = read(C / "gland_profiles.tsv")
coh.append(("SS", C / "gland_counts.tsv.gz", "gene", m.id, m.donor, m.area == "high"))
rows = []
coverage = []
genes = []
for name, path, g, spec, don, case in coh:
    full = read(path)
    total = full[spec].sum(0)
    mat = full[~full[g].duplicated(keep=False) & full[g].notna()].set_index(g)[spec]
    xx = np.log2(1 + mat * 1e6 / (total + 1))
    for key, gs in gene_sets.items():
        common = mat.index.intersection(gs)
        detected = (mat.loc[common].gt(0).mean(axis=1) >= 0.2).sum()
        eligible = len(common) >= 0.8 * len(gs) and detected >= 0.5 * len(gs)
        coverage.append([name, key, len(gs), len(common), detected, int(eligible)])
        if not eligible:
            continue
        val = xx.loc[common].mean(0)
        t = pd.DataFrame(dict(donor=don, case=case, expr=val.values)).pivot(
            index="donor", columns="case", values="expr"
        )
        assert t.notna().all().all()
        rows.extend([[name, key, id, a, b, b - a] for id, a, b in zip(t.index, t[False], t[True])])
        for gene, vals in xx.loc[common].iterrows():
            genes.append(
                [
                    name,
                    key,
                    gene,
                    vals.values[case.values].mean() - vals.values[~case.values].mean(),
                ]
            )
save(
    pd.DataFrame(coverage, columns="cohort family N measured detected eligible".split()),
    "footprint",
)
save(pd.DataFrame(genes, columns="cohort family gene delta".split()), "gene_shifts")
t = pd.DataFrame(rows, columns="cohort family unit ref case delta".split())
save(t, "pf_paired")
assert t.groupby(["cohort", "family", "unit"]).size().max() == 1
w = []
for key in fa.family:
    v = t[t.family == key]
    s = v[v.cohort != "SS"]
    g = v[v.cohort == "SS"]
    if len(s) != 16 or len(g) != 18:
        continue
    cols = []
    for e in (s, g):
        cols.extend(summary(e.delta))
    w.append([key, *cols])
z = pd.DataFrame(
    w,
    columns=["family"]
    + [r + "_" + x for r in ("skin", "gland") for x in ["n", "mean", "lo", "hi", "p"]],
)
z["p"] = np.where(z.skin_mean * z.gland_mean > 0, z[["skin_p", "gland_p"]].max(axis=1), 1)
for n in ["skin", "gland"]:
    z[n + "_q"] = st.false_discovery_control(z[n + "_p"])
z = bh(z).merge(fa[["family", "lead", "blocks"]])
save(z, "pf_joint")
print(z.sort_values("q").round(5).to_string(index=False))
z["same"] = z.skin_mean * z.gland_mean > 0
z["opposite_p"] = np.where(~z.same, z[["skin_p", "gland_p"]].max(axis=1), 1)
z["pooled_q"] = st.false_discovery_control(
    np.r_[z[["skin_p", "gland_p"]].max(axis=1), np.ones(len(z))]
)[: len(z)]
save(z, "pf_both")
