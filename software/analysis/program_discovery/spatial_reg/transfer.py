"""Transfer the named program discovery programs to spatial cohorts and genetic records."""

from support import *
import itertools

src = read(H.parent / "discovery/sets.tsv")
mods = ["T_IFN", "M_IFN", "M_IL6", "T_cycle", "E_DUOX", "G_CCL3", "A_SOCS"]
sets = src.set_index("key").loc[mods]
genes = {k: v.split("|") for k, v in sets.genes.items()}
assert all(len(set(v)) == 30 for v in genes.values())
sets["ibdverse"] = sets.index == "E_DUOX"
save(sets.reset_index(), "atlas_sets")
# Seven directional projections per disease, including all covered members.
A = P / "study_atlas/multi"
B = P / "shared_controls/multi"
C = P / "study_harmonization/multi"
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
projected = []
for name, path, g, spec, don, case in coh:
    full = read(path)
    total = full[spec].sum(0)
    mat = full[~full[g].duplicated(keep=False) & full[g].notna()].set_index(g)[spec]
    xx = np.log2(1 + mat * 1e6 / (total + 1))
    for key, gs in genes.items():
        common = mat.index.intersection(gs)
        detected = (mat.loc[common].gt(0).mean(axis=1) >= 0.2).sum()
        coverage.append([name, key, len(common), detected])
        if len(common) < 24 or detected < 15:
            continue
        val = xx.loc[common].mean(0)
        t = pd.DataFrame(dict(donor=don, case=case, expr=val.values)).pivot(
            index="donor", columns="case", values="expr"
        )
        assert t.notna().all().all()
        diff = t[True] - t[False]
        n = len(diff)
        if n == 1:
            continue
        test = st.ttest_1samp(diff, 0)
        signs = 1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n)) % 2)
        null = abs(signs @ diff.values)
        rows.append(
            [
                name,
                key,
                n,
                len(common),
                detected,
                (diff > 0).sum(),
                diff.mean(),
                diff.median(),
                *test.confidence_interval(),
                np.mean(null >= abs(diff.sum()) - 1e-9),
            ]
        )
        projected.extend(
            [[name, key, id, a, b, b - a] for id, a, b in zip(t.index, t[False], t[True])]
        )
save(pd.DataFrame(projected, columns="cohort program unit ref case delta".split()), "program_pairs")
save(pd.DataFrame(coverage, columns="cohort program mapped detected".split()), "program_coverage")
z = pd.DataFrame(
    rows, columns="cohort program pairs mapped detected higher mean median lo hi exact".split()
)
z["q"] = st.false_discovery_control(z.exact)
print(z.pivot(index="program", columns="cohort", values="mean").round(3))
print(z[z.program == "M_IFN"].round(3).to_string(index=False))
save(z, "program_spatial")
at = load("atac_joint").query("window==2000").groupby(["lineage", "gene"]).size().unstack("lineage")
geo = load("genetic_background")
reg = read(Gr / "gene.tsv", low_memory=False)
x = pd.DataFrame(
    [[k, v, int(k == "E_DUOX")] for k, gs in genes.items() for v in gs],
    columns=["program", "gene", "same_source"],
)
x = x.merge(
    reg[
        [
            "gene",
            "base_test",
            "base_q05",
            "interaction_test",
            "interaction_q05",
            "coloc_test",
            "pp80",
            "strict_support",
        ]
    ],
    on="gene",
    how="left",
).join(at, on="gene")
x["renal"] = x.gene.isin(load("renal_features").gene)
x["MNP"] = x.MonoMac == 5
x["T_cell"] = x["T"] == 3
save(x, "program_evidence")
rng = np.random.default_rng(2609)
rows = []
for key, h in x.groupby("program"):
    bg = geo[geo.gene.isin(h.gene)]
    null = np.zeros(5000)
    count = 0
    for t, a in bg.groupby(["coloc_test_q", "base_test_q", "interaction_test_q"]):
        w = geo[
            (geo.coloc_test_q == t[0])
            & (geo.base_test_q == t[1])
            & (geo.interaction_test_q == t[2])
        ]
        positive = (w.pp80 > 0).sum()
        count += len(a)
        null += rng.hypergeometric(positive, len(w) - positive, len(a), len(null))
    assert count == len(bg)
    obs = (bg.pp80 > 0).sum()
    rows.append(
        [
            key,
            key == "E_DUOX",
            len(bg),
            obs,
            null.mean(),
            *np.quantile(null, [0.025, 0.975]),
            (1 + sum(null >= obs)) / (1 + len(null)),
            (h.base_test > 0).sum(),
            (h.base_q05 > 0).sum(),
            (h.interaction_q05 > 0).sum(),
            h.MNP.sum(),
            h.T_cell.sum(),
            h.renal.sum(),
        ]
    )
r = pd.DataFrame(
    rows,
    columns="program same_source tested hit expected lo hi p base_passed eQTL iQTL MNP T renal".split(),
)
r.loc[~r.same_source, "q"] = st.false_discovery_control(r.loc[~r.same_source, "p"])
print(r.to_string(index=False))
save(r, "program_genetics")
