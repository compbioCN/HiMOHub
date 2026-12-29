"""Index the exact tests behind the 74 clinical panels. Tables hold every p and q."""

from style import *
import shutil

idx = read(here / "panels.tsv").set_index("panel")
rows = {}


def register(labels, method, fn, detail):
    for label in labels.split():
        assert label not in rows
        assert label in idx.index
        f = next(
            p
            for p in [data / (fn + ".tsv"), prev / "data" / (fn + ".tsv"), src / (fn + ".tsv")]
            if p.exists()
        )
        if not f.is_relative_to(here):
            dest = here / "stat_sources" / f.name
            dest.parent.mkdir(exist_ok=True)
            shutil.copyfile(f, dest)
            f = dest
        rows[label] = [method, os.path.relpath(f, here.parent), detail]


for r in grab("paired_correlations").itertuples():
    register(
        r.panel,
        "Two-sided Spearman correlation",
        "paired_correlations",
        f"n = {r.n}, rho = {r.rho:.4g}, nominal P = {r.p:.5g}.",
    )
register(
    "F6C S9C",
    "Centered paired bootstrap",
    "gap_test",
    "20,000 draws per test. BH over four contrasts. q < 0.002 for all donors and q < 0.007 in the matched-project subset.",
)
register(
    "F6D",
    "Rank regression with HC3 errors",
    "verse_link",
    "Black outlines show q_adj < 0.05 after BH across 204 adjusted blood and ileum associations.",
)
register(
    "F6G F6H",
    "Adjusted linear regression with HC3 errors",
    "verse_differences",
    "Adjusted epithelial PF030 and PF034 both have q = 0.02568 across 264 tests.",
)
register(
    "F6I F6J S9I S9J",
    "Conjunction of CD and UC regressions",
    "ibdome_shared",
    "Same-sign maximum two-sided P, otherwise 1. Ten of 36 have BH q_adj < 0.05.",
)
register(
    "F6K",
    "Two-sided Spearman correlations by diagnosis and center",
    "center_correlations",
    "Outlined cells have BH q < 0.05 across 144 correlations.",
)
for label, dx, k in [("F6L", "CD", "PF030"), ("F6M", "UC", "PF019")]:
    z = grab("conditional_main").query("dx==@dx and program==@k").iloc[0]
    register(
        label,
        "Immune-adjusted regression with HC3 errors",
        "conditional_main",
        f"{dx} {k}, P = {z.p:.5g}, BH q = {z.q:.5g} across 66 diagnosis-specific slopes.",
    )
register(
    "F6N",
    "Fixed-effect pooling of standardized slopes",
    "conditional_meta_main",
    "Inverse variance weights with smaller residual degrees of freedom. All four have BH q < 0.012 over 33 tests.",
)
register(
    "F6O",
    "Equal-weight t tests across source blocks",
    "external_meta",
    "BH over eight summaries. Four-program signed score in 16 blocks, P = 1.70e-6, q = 6.84e-6.",
)
register(
    "F6P F6Q S9P",
    "Within-diagnosis permutation of paired differences",
    "paired_permutation",
    "50,000 draws, BH over 76 correlations. CD PF003 q = 0.00988, CD PF007 q = 0.03395 and UC PF002 q = 0.00304.",
)
for label, dx in [("F6R", "CD"), ("F6S", "UC")]:
    z = (
        grab("external_effects")
        .query('dx==@dx and target=="active" and model=="immune" and program=="Joint"')
        .iloc[0]
    )
    register(
        label,
        "Active versus inactive, HC3 errors",
        "external_effects",
        f"{dx} joint score. Immune-adjusted P = {z.p:.5g}, BH q = {z.q:.5g} over 16 contrasts.",
    )
register(
    "S9A S9B",
    "Two-sided Mann-Whitney U test",
    "verse_program",
    "Five populations under two eligibility definitions. Ileal myeloid q = 0.000309 and epithelial q = 0.000199 in 84 paired donors.",
)
register(
    "S9K S9L S9M S9N S9O",
    "Standardized regression with HC3 errors",
    "ipss_adjust",
    "BH over six coefficients. All q < 0.010. Epi29 and DUOX each have q < 0.001 in both diagnoses.",
)
register(
    "S9Q",
    "Difference of independent HC3 estimates",
    "activity_difference",
    "BH across eight contrasts. Immune-adjusted UC colon minus CD ileum for joint score, P = 4.23e-8 and q = 3.38e-7.",
)
for label, dx in [("S9R", "UC"), ("S9S", "CD")]:
    a = grab("gut_tx_tests").query('dx==@dx and program=="Joint"').set_index("test").q
    register(
        label,
        "Paired t tests by arm and Welch contrast of changes",
        "gut_tx_tests",
        f"BH over 40 tests. Within treated q = {a.active:.5g}, within placebo q = {a.placebo:.5g}, treatment minus placebo q = {a.treated_minus_placebo:.5g}.",
    )
register(
    "F7A F7D F7E F7F F7G",
    "Five paired t tests per program with direction rule",
    "reversal",
    "Maximum P across two baseline and three treatment tests, set to 1 for inconsistent signs. Eight programs have BH direction_q < 0.05 over 14.",
)
register(
    "F7B",
    "Descriptive atlas localization",
    "localization",
    "Named cluster means locate high-scoring populations. No group contrast.",
)
register(
    "F7C",
    "Conjunction of two paired t tests",
    "reference_persistence",
    "Lesion at week 12 versus nonlesional skin at baseline. Max P with same-direction rule. PF009 BH q = 0.031 over 14 families.",
)
register(
    "F7H F7I F7J F7K",
    "Welch tests comparing within-person changes",
    "skin_control",
    "BH over 60 contrasts. Filled points meet q < 0.05 in H and I. PF006 and PF011 nonlesional changes both have q < 0.025.",
)
register(
    "F7L F7M F7N",
    "Welch test comparing change between arms",
    "interaction",
    "SK1 lesional q = 4.72e-12, nonlesional q = 3.65e-7, site contrast q = 0.000566.",
)
register(
    "F7O",
    "Two-sided Fisher exact test",
    "switch_archive",
    "SK1 reference switch with equality allowed at baseline. P = 1.427e-6 and BH q = 0.000171 over 120.",
)
register(
    "F7P F7Q",
    "Descriptive individual trajectories",
    "long_skin",
    "Longitudinal plot and alluvial counts for the same 27 participants. No parallel week 52 control.",
)
register(
    "F7R",
    "Conjunction of three paired t tests",
    "skin_programs",
    "T and myeloid IFN q = 0.0213, disjoint markers q = 0.0447 and 0.0222. BH over 28 signatures.",
)
register(
    "S10A S10C",
    "Two-sided exact sign test",
    "direction",
    "BH over 58 signatures. The eight displayed rows have q < 0.004. CCL20 P = 3.05e-5, q = 0.00148.",
)
register(
    "S10B",
    "Equal-weight one-sample t test across sources",
    "tissue_treatment",
    "Filled dots indicate BH q < 0.05 across signatures measured in at least five sources.",
)
for panel, k in zip("DEFG", ["PF026", "PF016", "PF014", "PF006"]):
    z = grab("coupling_adjusted").query('left==@k and right=="PF048"').iloc[0]
    register(
        "S10" + panel,
        "Pooled HC3 regression of within-study ranks",
        "coupling_adjusted",
        f"{k} with PF048, controlling both baseline scores by study. P = {z.p:.5g}, BH q = {z.q:.5g} across 91 pairs.",
    )
register(
    "S10H",
    "Welch contrast of paired changes per gene",
    "skin_genes",
    "BH q < 0.05 for nonlesional contrasts across 15,537 genes.",
)
register(
    "S10I",
    "Paired gene versus remainder tests",
    "opposed",
    "Conjunction with opposing sign rule across three studies. BH q < 0.05 over 288 member tests.",
)
register(
    "S10J",
    "Five paired t tests using matched genes",
    "matched_genes",
    "All eight families retained a reversal at BH q < 0.05 across 14 tests.",
)
register(
    "S10K S10L",
    "Paired t test of lesional changes",
    "cross_test",
    "Filled points indicate BH q < 0.05. Week labels indicate within-study visits.",
)
register(
    "S10M S10N",
    "Paired t test of the reference difference",
    "sk1_time_reference",
    "Week 12 q = 3.02e-8 and week 52 q = 4.32e-8. BH over two visits.",
)
register(
    "S10O S10P S10Q S10R",
    "Paired t tests comparing changes in skin and blood",
    "psort_tissue",
    "Combined results at week 12 all meet BH q < 0.05 for the displayed signatures. In drug strata, filled dots indicate q < 0.05.",
)
assert set(idx.index) == set(rows)
pd.DataFrame([[k, *rows[k]] for k in idx.index], columns="panel test data detail".split()).to_csv(
    here / "stats.tsv", sep="\t", index=False
)
