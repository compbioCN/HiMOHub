from style import *

p = Page("S12", height=247)
a = read(ROOT / "cohort_design/blueprint/audit/bulk")
a.to_csv("bulk/comparisons.tsv", sep="\t", index=False)
ax = p.panel("A", (0, 0, 91, 44), "Bulk contrasts by study design", (29, 7, 7, 12))
bydesign = (
    a.groupby(["用途", "modality"])
    .size()
    .unstack()
    .loc[
        [
            "核对病例参照",
            "核对干预或其他设计",
            "随访独立检验",
            "局部比较",
            "辅助比较",
            "复核材料及对照",
        ]
    ]
)
ys = np.arange(len(bydesign))
ax.barh(ys, bydesign.array, height=0.72, color=BLUE, label="Array")
ax.barh(ys, bydesign.bulk_RNA, left=bydesign.array, height=0.72, color=TEAL, label="RNA-seq")
for y, z in enumerate(bydesign.sum(1)):
    ax.text(z + 8, y, str(z), va="center")
ax.set_yticks(
    ys, labels=["Reference", "Other design", "Follow-up", "Local", "Auxiliary", "Recheck"]
)
ax.set_ylim(5.5, -0.55)
ax.set_xlim(0, 560)
ax.set_xticks(np.arange(0, 501, 100))
ax.set_xlabel("Contrasts")
ax.tick_params(axis="y", length=0)
legend(ax, "center right")
ax = p.panel("B", (92, 0, 91, 44), "Explicit healthy controls", (30, 13, 8, 12))
r = a[a["旧组织合并候选"] == "是"].copy()
r["unit_type"] = np.where(r.unit == "sample", "Sample", "Person")
d = (
    r.groupby(["unit_type", "modality", "明示健康且每臂至少5单位"])
    .size()
    .unstack()
    .fillna(0)
    .loc[[("Sample", "array"), ("Sample", "bulk_RNA"), ("Person", "array"), ("Person", "bulk_RNA")]]
)
stack(
    ax,
    d[["是", "否"]].div(d.sum(1), axis=0) * 100,
    ["Sample, array", "Sample, RNA", "Person, array", "Person, RNA"],
    ["Retained", "Other"],
    [PURPLE, PAL[2]],
    np.array(d.sum(1), int),
)
legend(ax, "lower center", bbox_to_anchor=(0.5, 1), ncol=2)
ax.set_xlabel("Reference contrasts (%)")
e = bulk("effects")
v = bulk("coverage")
t = bulk("tests")
c = bulk("contexts")
st = bulk("stability")
ax = p.panel("C", (0, 44, 91, 45), "Loading stability", (19, 8, 6, 12))
u = (
    st.groupby("module")
    .cosine.mean()
    .rename("cos")
    .reset_index()
    .merge(t, on="module")
    .merge(c[["idx", "n1", "n0"]], left_on="train", right_on="idx")
)
for flag, title, color in [(True, "Array", BLUE), (False, "RNA-seq", TEAL)]:
    d = u.loc[(u.assay == "array") == flag]
    ax.scatter(d.n1 + d.n0, np.log10(1 - d.cos), c=color, s=7, lw=0, alpha=0.66, label=title)
ax.set_xscale("log")
ax.set_ylim(-6.3, -1.25)
ax.set_xlim(17, 840)
logticks(ax.xaxis, [20, 50, 100, 200, 500])
ax.set_yticks([-6, -5, -4, -3, -2])
ax.set_xlabel("Training units")
ax.set_ylabel("log10 distance")
legend(ax, "upper right")
ax = p.panel("D", (92, 44, 91, 45), "Module transfer across platforms", (28, 13, 9, 12))
v = v[v["split"] != "discovery"].merge(
    t[["module", "assay"]].rename(columns={"assay": "learned"}), on="module"
)
v = v.merge(e[["idx", "module", "coherence", "null_95"]], how="left", on=["idx", "module"])
v["classification"] = np.select(
    [v.coverage < 0.8, v.coherence > v.null_95], ["Low", "Preserved"], "Other"
)
v["path"] = (
    np.where(v.learned == "array", "Array", "RNA")
    + " → "
    + np.where(v.assay == "array", "array", "RNA")
)
d = (
    v.groupby(["path", "classification"])
    .size()
    .unstack()
    .fillna(0)
    .loc[["Array → array", "RNA → RNA", "RNA → array", "Array → RNA"]]
)
stack(
    ax,
    d[["Preserved", "Other", "Low"]].div(d.sum(1), axis=0) * 100,
    d.index,
    ["Preserved", "Other", "Low coverage"],
    [TEAL, GOLD, PAL[2]],
    np.array(d.sum(1), int),
)
legend(ax, "lower center", bbox_to_anchor=(0.36, 1), ncol=3, handlelength=0.85, columnspacing=0.75)
ax.set_xlabel("Held-out projections (%)")
v.to_csv("bulk/projections.tsv", sep="\t", index=False)
ax = p.panel("E", (0, 89, 91, 49), "Oral lichen planus", (22, 13, 5, 12))
d = e[e.context == "0804_Oral_mucosa"]
cross = d[d["split"] == "cross"]
same = d[(d["split"] == "discovery") & d.module.isin(cross.module)]
ys = np.arange(len(cross))
grid(ax)
forest(ax, same, ys - 0.22, TEAL, "GSE303468")
forest(ax, cross, ys + 0.22, BLUE, "GSE38616", "s")
ax.set_yticks(ys, labels=cross.top_gene)
ax.set_ylim(6.5, -0.5)
ax.set_xlim(-2.7, 2.7)
legend(ax, "lower center", bbox_to_anchor=(0.47, 1), ncol=2)
ax.set_xlabel("Module difference (SD)")
ax = p.panel("F", (92, 89, 91, 49), "Omission of the first measured gene", (16, 8, 6, 12))
val = e[e["split"] != "discovery"]
s = val.effect * val.top_removed < 0
ax.plot([-2.5, 3.5], [-2.5, 3.5], lw=0.8, c="black", ls="--", zorder=0)
for flag, color, lab in [(False, BLUE, "Same sign"), (True, RED, "Reversed")]:
    x = val[s == flag]
    ax.scatter(
        x.effect,
        x.top_removed,
        c=color,
        s=8,
        alpha=0.75,
        lw=0,
        label=lab + " (" + format(len(x), ",") + ")",
    )
ax.set_xlim(-2.6, 3.6)
ax.set_ylim(-2.6, 3.6)
ax.set_xlabel("Full effect (SD)")
ax.set_ylabel("Reduced (SD)")
legend(ax, "upper left")
ax = p.panel("G", (0, 138, 91, 64), "RT-qPCR technical duplicates", (17, 9, 6, 12))
r = bulk("duplicates").dropna()
d = r.a - r.b
ax.scatter((r.a + r.b) / 2, d, color=PURPLE, lw=0, s=4, alpha=0.4)
ax.set_xlim(3, 33)
ax.set_ylim(-6, 8.5)
for level in [d.mean(), d.mean() - 1.96 * d.std(), d.mean() + 1.96 * d.std()]:
    ax.axhline(level, c="black" if level == d.mean() else RED, ls="--", lw=0.75)
mark(ax, 0.04, 0.91, f"{len(r):,} duplicate pairs")
ax.set_xlabel("Mean Ct")
ax.set_ylabel("Ct difference")
ax = p.panel("H", (92, 138, 91, 64), "SLE blood targets", (20, 7, 5, 12))
d = bulk("qpcr").sort_values("effect", ascending=False)
ys = np.arange(len(d))
grid(ax)
forest(ax, d, ys, BLUE, "Recalculated")
ax.scatter(
    d.reference,
    ys,
    marker="D",
    s=12,
    lw=0.4,
    edgecolors="white",
    c=RED,
    label="Deposited",
    zorder=4,
)
ax.set_yticks(ys, labels=d.gene)
ax.set_ylim(13.5, -0.5)
ax.set_xlim(-0.6, 4.8)
legend(ax, "lower right")
ax.set_xlabel("SLE − control (−ΔCt)")
for label, x, tag, file, left, right, xlab, ylab in [
    ("I", 0, "Gingival miRNA arms", "pairs", "5p", "3p", "5p change (log2 CPM)", "3p Δlog2 CPM"),
    (
        "J",
        92,
        "Circular and host RNA in gingiva",
        "links",
        "linear",
        "circ",
        "Host RNA change (log2 CPM)",
        "circ Δlog2 CPM",
    ),
]:
    ax = p.panel(label, (x, 202, 91, 45), tag, (16, 8, 6, 13))
    arm = read("oral/" + file)
    a = arm["pooled_" + left]
    b = arm["pooled_" + right]
    discord = a * b < 0
    for mask, col in [(~discord, BLUE), (discord, RED)]:
        ax.scatter(a[mask], b[mask], c=col, lw=0, alpha=0.72, s=7)
    grid(ax)
    ax.axhline(0, c="black", lw=0.5, ls="--", zorder=0)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    if x == 0:
        ax.set_xlim(-6, 4.4)
        ax.set_ylim(-3.8, 3.9)
    else:
        ax.set_xlim(-3.3, 3.8)
        ax.set_ylim(-4, 5.25)
    mark(ax, 0.03, 0.88, "Spearman r = " + format(a.corr(b, method="spearman"), ".2f"))
p.save()
write(
    "S12",
    [
        (
            "program discovery design, bulk audit",
            "bulk/comparisons.tsv",
            "All 677 existing bulk contrasts cover 486 arrays and 191 RNA sequencing comparisons. Design classes follow the study audit. Recheck denotes contrasts whose specimen or reference still needs review.",
        ),
        (
            "program discovery design, bulk audit",
            "bulk/comparisons.tsv",
            "Within 274 original material-specific reference contrasts, 99 have explicit healthy controls and at least five units per arm. Numbers at right give all contrasts in each stratum. Person includes donor, subject and twin-pair designs as coded in the audit. RNA denotes RNA-seq.",
        ),
        (
            "modules.py",
            "bulk/stability.tsv",
            "For each of 442 discovery modules, the mean cosine compares original loadings with those refitted in 50 subsamples of 80% of the training units. Membership and residuals are fixed. Distance equals one minus the mean cosine. A smaller distance indicates more stable loadings.",
        ),
        (
            "modules.py",
            "bulk/projections.tsv",
            "Held-out source projections are grouped by training and test assay. A module required 80% of core genes to be measured. Preserved indicates residual coherence above the 95th percentile of 100 variability-matched random gene sets. Counts at right include low-coverage tests. RNA denotes RNA-seq.",
        ),
        (
            "modules.py",
            "bulk/effects.tsv",
            "Seven of nine oral mucosa modules could be scored in both GSE303468 (RNA-seq, 16 cases and 10 controls) and GSE38616 (array, seven per group). Labels indicate the leading connectivity gene. Points and 95% HC3 t intervals show case minus control in within-study SD units. Platform and study are confounded.",
        ),
        (
            "modules.py",
            "bulk/effects.tsv",
            "Each point compares one held-out case–reference coefficient with that after removing the first observed gene by discovery connectivity. The remaining weights are fixed, and scores are rescaled before refitting. The dashed line denotes equality.",
        ),
        (
            "GEO GSE193174, verify.py",
            "bulk/duplicates.tsv",
            "Bland–Altman plot of the 4,329 complete target-by-sample duplicates in GSE193174. The center line is the mean Ct difference and red lines show the mean ± 1.96 SD. Each pair is a technical measurement.",
        ),
        (
            "GEO GSE193174, verify.py",
            "bulk/qpcr.tsv",
            "Fourteen targets exactly match the 30-gene RTP4 module from SLE blood. Recomputed negative delta Ct uses the geometric mean of duplicate-averaged Ct values of ACTB, GAPDH and B2M. The unadjusted mean differences and Welch 95% intervals use complete duplicates. Diamonds use all deposited normalized values. The target panel cannot recover the full module.",
        ),
        (
            "GEO GSE189022, oral.py",
            "oral/pairs.tsv",
            "Gingival case minus control changes for distinct 5p and 3p products of 182 precursors. Both mature sequences are uniquely labeled and have at least ten reads in four specimens. Each axis compares four periodontitis specimens with two controls in TMM-normalized log2 counts per million. Red marks opposite signs. Correlations across features are descriptive.",
        ),
        (
            "GEO GSE189022, oral.py",
            "oral/links.tsv",
            "Circular and host-transcript changes for 419 genes in the same specimens. One unambiguous, well-measured circular junction was selected per host by mean count. Red indicates opposing directions. The probe-only GSE352949 comparison is retained separately and was not joined by host symbol.",
        ),
    ],
)
