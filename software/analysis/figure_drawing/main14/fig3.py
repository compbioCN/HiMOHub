from base import *

q = WorkbookData(3)
scr = get(m, "screen")
study = get(m, "study").query('fold!="Set aside"')
cmp = get(m, "compare").query('fold!="Set aside"')
axes = get(m, "two_axes")
su = get(m, "subtypes")
sust = get(m, "subtype_studies").query('scope=="Subtype"')
comp = get(m, "comparison")
compstud = get(m, "comparison_studies")
shuf = get(m, "subtype_shuffle")
index = get(m, "index")


def read(panel, title, key, desc, df=None):
    q.raw(panel, title, m, key, desc, df)


for part, t in scr.groupby("partition"):
    bh(t)
    bh(t, "weakest_p", "weakest_q")
    fold = "Discovery" if part == "Discovery" else "Held out"
    for j, z in t.iterrows():
        a1 = study[(study.fold == fold) & (study.code == z.code)]
        assert len(a1) == z.sources and a1.n.sum() == z.n
        ttest(a1.mean_r, z, "mean_r", ("lower", "upper"))
hits = scr.query('partition=="Validation" and q<.05').sort_values("mean_r", ascending=False)
assert len(hits) == 15 and hits.weakest_q.min() > 0.05
cols = [
    "GSE298578",
    "GSE194078",
    "GSE175453",
    "GSE296117",
    "5bd01deb-01e",
    "GSE309906",
    "GSE163314",
    "GSE307297",
    "GSE231993",
    "2b81ecc4-6ee",
    "8e47ed12-c65",
    "56bbabcb-396",
    "9bfecd44-e6b",
]
labels = [
    "PBMC 1",
    "PBMC 2",
    "Blood 1",
    "Joint fluid",
    "Skin",
    "Blood 2",
    "Blood 3",
    "Lung",
    "Colon",
    "Uterus",
    "Ileum",
    "Rectum",
    "Sigmoid",
]
assert (
    index.set_index("source").loc[cols].partner.tolist()
    == ["NK"] * 5 + ["B"] * 4 + ["Endothelial"] * 2 + ["Fibroblast"] * 2
)
index.insert(0, "heatmap_label", index.source.map(dict(zip(cols, labels))))
hm = (
    study.query('fold=="Held out"')
    .pivot(index="program", columns="source", values="mean_r")
    .loc[hits.program, cols]
)
hm.columns = labels
read(
    "A",
    "A | Correlations",
    "study",
    "Source means as plotted, in display order. The color scale saturates at ±0.8. Empty cells lack measurable program scores.",
    hm.reset_index(),
)
read(
    "A, B",
    "AB | Source groups",
    "index",
    "Donor counts within studies. Uterus represents endometrium. Third partners are shown above the columns. The tissue and accession fields identify the original study.",
)
read(
    "A, B",
    "AB | Source observations",
    "study",
    "Adjusted rank correlations across donors averaged over six gene allocations. mean_r averages the three lineage pairs. n counts matched donor records within the source.",
    study,
)
read(
    "A, B",
    "AB | Gene allocations",
    "arms",
    "Three disjoint arms per program. Each lineage pair used all six ordered assignments of two distinct arms.",
)
sel = scr.loc[(scr.partition != "Held out") & scr.code.isin(hits.code)].copy()
sel.insert(0, "row", sel.code.map(dict(zip(hits.code, range(1, 16)))))
read(
    "B",
    "B | Forest plot",
    "screen",
    "Unweighted source mean r with 95% t intervals. Validation is the subset of held-out tests selected by discovery. q is adjusted for 53 tests in validation.",
    sel.sort_values(["row", "partition"]),
)
read(
    "B",
    "B | Program tests",
    "screen",
    "Discovery and Validation BH families have 70 and 53 tests. Held out is an overlapping exploratory screen of 57 tests, not additional records. weakest_q tests all three edges together.",
)
for fold, y in axes.groupby("fold"):
    bh(y)
    for j, z in y[y.measure == "difference"].iterrows():
        part = cmp[(cmp.fold == fold) & ((cmp.kind == z.kind) | (z.kind == "All"))]
        assert part.n.sum() == z.n and len(part) == z.sources
        ttest(part.difference, z, "mean", ("lower", "upper"))
eq(cmp.within, (cmp.Early + cmp.IFN) / 2, 1.0e-6)
eq(cmp.difference, cmp.within - cmp.cross_r, 1.0e-5)
read(
    "C, D",
    "CD | Paired lines",
    "compare",
    "One line per source. Same is within, the mean IFN and immediate early r. Mixed is cross_r. Difference is within minus cross_r. kind denotes the third lineage category.",
    cmp,
)
read(
    "C, D, E",
    "CDE | Source contrasts",
    "two_axes",
    "Two-sided source-level t tests against zero and 95% t intervals. BH covers 24 tests per partition. The rows with measure = difference supply the plotted comparisons.",
)
keys = ["T_id", "MonoMac_id", "first", "second"]
for fold, y in su.groupby("fold"):
    bh(y)
bh(shuf, "p_shuffle", "q_shuffle")
suh = su.query('fold=="Held out" and q<.05').sort_values("mean_r", ascending=False)[keys].copy()
suh.insert(0, "row", range(1, len(suh) + 1))
sel2 = suh.merge(su, on=keys).sort_values(["row", "fold"])
subraw = suh.merge(sust, on=keys)
assert len(sel2) == 6 and sel2.q.max() < 0.05
for j, z in sel2.iterrows():
    raw = subraw[(subraw.row == z.row) & (subraw.fold == z.fold)]
    assert len(raw) == z.sources and raw.n.sum() == z.donor_records
    ttest(raw.r, z, "mean_r")
read(
    "F",
    "F | Plotted pairs",
    "subtypes",
    "Selected T and monocyte subtype correlations in plot order. Each correlation uses two assignments of disjoint gene halves. The right-hand q values use the held-out sources.",
    sel2,
)
read(
    "F",
    "F | Pair observations",
    "subtype_studies",
    "Source-level subtype correlations for the three plotted tests. n is the within-source number of matched donors for a subtype pair.",
    subraw,
)
read(
    "F",
    "F | Subtype tests",
    "subtypes",
    "All T and myeloid subtype tests. Two-sided one-sample t tests across source groups with 95% t intervals. BH over 624 discovery tests or 66 held-out tests.",
)
read(
    "F",
    "F | Subtype genes",
    "subtype_arms",
    "Genes used in the two nonoverlapping arms. Early TF denotes immediate early transcription factors.",
)
read(
    "F",
    "F | Donor permutations",
    "subtype_shuffle",
    "Secondary test of donor matching. 9,999 residual permutations within source, reference class, diagnosis and treatment. Two-sided empirical P with plus-one adjustment and BH across 66 tests.",
)
for fold, y in comp.groupby("fold"):
    bh(y)
    raw = compstud[compstud.fold == fold]
    for j, z in y.iterrows():
        assert raw.n.sum() == z.n and len(raw) == z.sources
        ttest(raw.target - raw[z.comparison], z, "delta")
read(
    "G",
    "G | Specificity",
    "comparison",
    "Target FOXP3+ T cell and VCAN+ monocyte IFN correlation minus that with the indicated replacement. Paired source-level t tests with 95% t intervals and BH over three tests per partition.",
)
read(
    "G",
    "G | Paired sources",
    "comparison_studies",
    "Matched-source inputs. Other cells exclude the indicated subtype from its parent lineage. All columns within a source use the same matched donor records.",
)


def audit(panel, scope, test, n, p, source, note):
    q.check(
        panel,
        scope,
        test,
        n,
        p,
        "response_endotypes/modules28/public/Module28_" + source + ".tsv",
        note,
    )


audit(
    "A",
    "Three-lineage coordination",
    "Descriptive means of adjusted donor rank correlations. Selection tests in B.",
    "13 held-out sources, 136 donor records. 6–13 sources per displayed program.",
    "No cellwise P. See B | Forest plot.",
    "study",
    "The same donors contribute all three lineages. Gray marks insufficient coverage.",
)
audit(
    "B",
    "Study-level coordination",
    "Two-sided one-sample t test and 95% t interval across sources. BH by partition.",
    "31 discovery sources, 1,200 donor records. 13 held-out sources, 136 records. Program-specific n in B | Forest plot.",
    "IFN validation P = 0.0001819844706, q = 0.007461657462. BH over 70 discovery and 53 validation tests.",
    "screen",
    "15 validated mean effects. No validation signal passed the three-edge intersection–union criterion.",
)
for i, key in enumerate(["Discovery", "Held out"]):
    t = axes[(axes.fold == key) & (axes.kind == "All") & (axes.measure == "difference")].iloc[0]
    audit(
        "CD"[i],
        key + " paired correlations",
        "Paired two-sided t test across sources. BH over 24 tests in the partition.",
        f"{t.sources} sources, {t.n} donor records",
        f"P = {t.p:.10g}, q = {t.q:.10g}",
        "two_axes",
        "Within-program IFN and immediate early correlations versus mixed-program correlations. Exploratory.",
    )
audit(
    "E",
    "Partner-stratified differences",
    "Paired two-sided t tests and 95% t intervals across sources. Same 24-test correction as D.",
    "All 13 (136 records), immune 9 (90), structural 4 (46).",
    "All q = 0.01939543525, immune q = 0.02638360978, structural q = 0.392614965.",
    "two_axes",
    "The pooled estimate reuses panel D. Subgroup tests do not test a between-group difference.",
)
audit(
    "F",
    "Subtype associations",
    "Two-sided one-sample t tests and 95% t intervals. BH over 624 and 66 tests.",
    "Top to bottom, 4, 5 and 6 held-out sources (41, 51 and 62 donor records).",
    "FOXP3+ and VCAN+ P = 0.0006073571469, q = 0.04008557169. All exact values in F | Plotted pairs.",
    "subtypes",
    "The IFN pairing also passed the residual permutation test (q = 0.0066). The two early TF associations did not.",
)
audit(
    "G",
    "Subtype specificity",
    "Paired two-sided t tests and 95% t intervals. BH over three comparisons per partition.",
    "9 discovery sources (218 donor records), 4 held-out sources (41).",
    "Held-out q = 0.3000004199, 0.2283578444 and 0.2283578444, respectively.",
    "comparison",
    "The plotted upper limit now includes the entire 95% interval for replacement of the myeloid subtype.",
)
q.write()
