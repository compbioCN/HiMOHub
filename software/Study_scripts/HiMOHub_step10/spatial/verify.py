"""Check published point estimates and source-level denominators after rebuilding."""

from support import *

checks = []


def verify(target, key, value, expected, tol=1e-8):
    assert np.isfinite(value) and abs(value - expected) < tol, (key, value, expected)
    checks.append([target, key, value, expected, tol])


t = load("kidney_cross")
verify("F4B", "Shared genes", len(t), 355)
u = t[(t.fdr_Xenium < 0.05) & (t.fdr_DSP < 0.05)]
verify("F4B", "Both q < .05", len(u), 23)
verify("F4B", "Concordant hits", sum(u.effect_Xenium * u.effect_DSP > 0), 21)
verify(
    "F4E",
    "Glomerular cells",
    load("renal_units").query("cell=='Whole' and region=='Glom'").n.sum(),
    67345,
)
t = load("renal_decompose").query("gene=='C1Q' and model=='main'").set_index("term")
verify("F4F", "C1Q RNA share term (%)", 100 * t.loc["Composition", "fraction"], 30.9, 0.05)
verify("F4F", "C1Q within MNP term (%)", 100 * t.loc["Myeloid_state", "fraction"], 42.1, 0.05)
verify("S5J", "Adjacency tests", len(load("adjacent")), 165)
v = load("genetic_counts").query("trait=='IBD' and h==0.8 and strict==0").iloc[0]
for k, expected in [("n", 164), ("genes", 70), ("same_context", 33)]:
    verify("F5B", k, v[k], expected)
u = load("gingiva_methylation")
verify("F5G", "Common probes", len(u), 342119)
verify("F5G", "Joint hits", (u.q < 0.05).sum(), 2771)
u = load("matched_recheck")
verify("F5G", "Matched probes", len(u), 28)
verify("F5G", "Matched genes", u.gene.nunique(), 26)
verify("F5H", "Paired samples", load("mz_partial").i.nunique(), 36)
verify(
    "F5H",
    "Adjusted MZB1 r",
    load("partial_retest").query('gene=="MZB1" and model=="Plasma"').r.iloc[0],
    -0.163,
    0.0005,
)
v = load("gingiva_mapped")
verify("F5J", "Named cells", v.n.sum(), 61897)
verify("F5J", "Gingival donors", v.donor.nunique(), 25)
v = load("gingiva_parts").query("gene=='MZB1'").set_index("term")
for k, expected in [("Total", 769.08), ("Plasma_mix", 792.99), ("Plasma_state", -28.80)]:
    verify("F5K", k, v.loc[k, "effect"], expected, 0.005)
v = load("vascular_delta").query("cell1=='GJA5' and cell2=='CA4' and scope=='Williams'").iloc[0]
for k, expected, tol in [
    ("n1", 7, 0.01),
    ("n0", 13, 0.01),
    ("effect", -1.97, 0.005),
    ("q", 0.0037, 0.00005),
]:
    verify("S8D", k, v[k], expected, tol)
save(
    pd.DataFrame(checks, columns="panel statistic observed benchmark tolerance".split()),
    "verified_estimates",
)
print(len(checks), "checks passed")
