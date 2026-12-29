from style import *

p = Page("S12", height=247)
a = bulk("comparisons")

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
ax = p.panel("C", (0, 44, 55, 48), "Loading stability", (15, 13, 4, 12))
u = (
    st.groupby("module")
    .cosine.mean()
    .rename("cos")
    .reset_index()
    .merge(t, on="module")
    .merge(c[["idx", "n1", "n0"]], left_on="train", right_on="idx")
)
u.to_csv("data/stability.tsv", sep="\t", index=False)
for flag, title, color in [(True, "Array", BLUE), (False, "RNA-seq", TEAL)]:
    d = u.loc[(u.assay == "array") == flag]
    ax.scatter(d.n1 + d.n0, np.log10(1 - d.cos), c=color, s=7, lw=0, alpha=0.66, label=title)
ax.set_xscale("log")
ax.set_ylim(-6.3, -1.25)
ax.set_xlim(17, 840)
logticks(ax.xaxis, [20, 100, 500])
ax.set_yticks([-6, -5, -4, -3, -2])
ax.set_xlabel("Training units")
ax.set_ylabel("log10 distance")
legend(ax, "lower center", bbox_to_anchor=(0.36, 1), ncol=2, columnspacing=0.6)
ax = p.panel("D", (55, 44, 75, 48), "Module transfer", (26, 13, 9, 12))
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
v.to_csv("data/projections.tsv", sep="\t", index=False)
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
    ["Preserved", "Other", "Low"],
    [TEAL, GOLD, PAL[2]],
    np.array(d.sum(1), int),
)
legend(ax, "lower center", bbox_to_anchor=(0.32, 1), ncol=3, handlelength=0.85, columnspacing=0.75)
ax.set_xlabel("Held-out projections (%)")
ax = p.panel("E", (130, 44, 53, 48), "Core gene omission", (15, 8, 5, 12))
q = data("replication").query("scope=='all'").pivot(index="module", columns="scenario", values="q2")
n = (q[q.Full < 0.05] < 0.05).sum()
labs = ["Full", "Top1", "Top5", "Top10", "Half", "Odd", "Even"]
for j, (k, v) in enumerate(zip(labs, n[labs])):
    ax.barh(6 - j, v, color=[BLUE, TEAL, TEAL, TEAL, TEAL, PURPLE, PURPLE][j], height=0.68)
    ax.text(v + 1, 6 - j, str(v), va="center")
ax.set_yticks(np.arange(7)[::-1], ["Full", "−1", "−5", "−10", "−½", "Odd", "Even"])
ax.set_xlim(0, 46)
ax.set_xticks([0, 20, 40])
ax.set_xlabel("Retained modules")
ax = p.panel("F", (0, 92, 55, 49), "Gene influence", (14, 13, 4, 12))
t = data("influence")
for flip, col, lab in [(False, BLUE, "Stable"), (True, RED, "Reversal")]:
    v = t[t.flips.gt(0) == flip]
    ax.scatter(abs(v.full), v.change, color=col, s=5, alpha=0.57, lw=0, label=lab, rasterized=True)
ax.axvline(0.2, c="black", lw=0.65, ls="--")
legend(ax, "lower center", ncol=2, bbox_to_anchor=(0.4, 1), columnspacing=0.6)
ax.set(xlabel="Absolute effect (SD)", ylabel="Max |Δ| (SD)")
ax = p.panel("G", (55, 92, 65, 49), "Oral lichen planus", (19, 13, 4, 12))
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
legend(ax, "lower center", bbox_to_anchor=(0.38, 1), ncol=2, columnspacing=0.5, handlelength=0.75)
ax.set_xlabel("Module difference (SD)")
ax = p.panel("H", (120, 92, 63, 49), "Skin gene overlap", (14, 14, 4, 13))
z = data("skin").query("split=='cross' and coverage>=0.8")
rng = np.random.default_rng(379131)
for i, (lab, c) in enumerate([("Shared", TEAL), ("Distinct", PURPLE)]):
    for j, mod in enumerate(["0601_Skin_02", "0602_Skin_04", "0601_Skin_11", "0602_Skin_08"]):
        x = z[(z.module == mod) & (z.component == lab)].effect
        w = j + 0.19 * (2 * i - 1)
        ax.scatter(
            rng.uniform(w - 0.09, w + 0.09, len(x)),
            x,
            s=10,
            lw=0.25,
            edgecolor="white",
            color=c,
            label=lab if j == 0 else None,
            alpha=0.89,
        )
        ax.plot([w - 0.16, w + 0.16], [x.median()] * 2, c="black", lw=0.85)
ax.axhline(0, lw=0.6, color="black", ls="--")
ax.set_xticks(range(4), ["PsO", "AD", "PsO", "AD"])
ax.set(xlim=(-0.48, 3.48), ylabel="Effect (SD)")
mark(ax, 0.25, -0.35, "GJB2", ha="center")
mark(ax, 0.75, -0.35, "OAS2", ha="center")
ax.axvline(1.5, c="#B2C7DA", lw=0.7)
legend(ax, "lower center", bbox_to_anchor=(0.45, 1), ncol=2, columnspacing=0.55)
ax = p.panel("I", (0, 141, 55, 61), "RT-qPCR duplicates", (14, 9, 4, 12))
r = bulk("duplicates").dropna()
d = r.a - r.b
ax.scatter((r.a + r.b) / 2, d, color=PURPLE, lw=0, s=4, alpha=0.4)
ax.set_xlim(3, 33)
ax.set_ylim(-6, 8.5)
for level in [d.mean(), d.mean() - 1.96 * d.std(), d.mean() + 1.96 * d.std()]:
    ax.axhline(level, c="black" if level == d.mean() else RED, ls="--", lw=0.75)
mark(ax, 0.04, 0.91, f"{len(r):,} pairs")
ax.set_xlabel("Mean Ct")
ax.set_ylabel("Ct difference")
ax = p.panel("J", (55, 141, 68, 61), "SLE blood targets", (19, 7, 4, 12))
d = bulk("qpcr").sort_values("effect", ascending=False)
ys = np.arange(len(d))
grid(ax)
forest(ax, d, ys, BLUE, "Refit")
ax.scatter(
    d.reference, ys, marker="D", s=12, lw=0.4, edgecolors="white", c=RED, label="Source", zorder=4
)
ax.set_yticks(ys, labels=d.gene)
ax.set_ylim(13.5, -0.5)
ax.set_xlim(-0.6, 4.8)
legend(ax, "lower right")
ax.set_xlabel("SLE − control (−ΔCt)")
ax = p.panel("K", (123, 141, 60, 61), "Reference sensitivity", (14, 14, 4, 13))
z = data("references").pivot(index="gene", columns="method", values="effect")
ax.plot([-0.75, 4.6], [-0.75, 4.6], lw=0.8, c="black", ls="--")
for j, (k, c) in enumerate([("ACTB", RED), ("B2M", TEAL), ("GAPDH", PURPLE)]):
    ax.scatter(z.Source, z[k], s=11, lw=0.2, c=c, edgecolor="white", label=k)
ax.annotate(
    "XAF1",
    xy=(z.loc["XAF1", "Source"], z.loc["XAF1", "B2M"]),
    xytext=(1.25, -0.78),
    arrowprops=dict(arrowstyle="-", lw=0.7, shrinkB=3),
)
ax.set_xlabel("Three genes (−ΔCt)")
ax.set_ylabel("One gene (−ΔCt)")
legend(
    ax,
    "lower center",
    bbox_to_anchor=(0.4, 1),
    ncol=3,
    columnspacing=0.45,
    handlelength=0.65,
    handletextpad=0.16,
)
for label, x, tag, file, left, right, xlab, ylab in [
    ("L", 0, "Gingival miRNA arms", "pairs", "5p", "3p", "5p Δlog2 CPM", "3p Δlog2 CPM"),
    ("M", 61, "Gingival circRNA", "links", "linear", "circ", "Host Δlog2 CPM", "circ Δlog2 CPM"),
]:
    ax = p.panel(label, (x, 202, 61, 45), tag, (16, 8, 6, 13))
    arm = read(O / "oral" / file)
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
    mark(ax, 0.03, 0.88, "ρ = " + format(a.corr(b, method="spearman"), ".2f"))
ax = p.panel("N", (122, 202, 61, 45), "Direction mismatch", (14, 13, 4, 12))
v = data("oral")
for i, (tag, c) in enumerate([("miRNA", BLUE), ("Circular", PURPLE)]):
    z = v[v.assay == tag]
    ax.bar(
        np.arange(3) + 0.18 * (2 * i - 1),
        100 * z.discordant / z.n,
        width=0.32,
        color=c,
        label=["miRNA", "circRNA"][i],
    )
ax.set_ylabel("Opposing signs (%)")
ax.set_xticks([0, 1, 2], ["All", "PD+", "PD−"])
legend(ax, "lower center", bbox_to_anchor=(0.43, 1), ncol=2)
p.save()
src = read(O / "S12").set_index("panel")
out = []


def earlier(letter, old, table=None):
    u = src.loc["S12" + old]
    f = table or os.path.relpath(O / u.data, HERE)
    out.append(["S12" + letter, u.source, f, u.legend])


def fresh(letter, source, stem, legend):
    out.append(["S12" + letter, source, "data/" + stem + ".tsv", legend])


earlier("A", "A")
earlier("B", "B")
earlier("C", "C", "data/stability.tsv")
earlier("D", "D", "data/projections.tsv")
fresh(
    "E",
    "Frozen bulk modules, transfer.py",
    "replication",
    "Retention of the original 38 modules with evidence for the training direction in at least two held-out source groups. The first three omissions remove the first one, five or ten measured genes by discovery connectivity. Half drops the leading half. Odd and even retain alternating ranks. Weights and original training signs are fixed. Standardization, contrast tests and BH correction over 442 modules were repeated per scenario. Twenty-nine modules passed every scenario.",
)
fresh(
    "F",
    "Frozen bulk modules, transfer.py",
    "influence",
    "The largest absolute change after successively omitting each measured gene is shown for 1,134 held-out projections. A reversal indicates that at least one omission changed the sign. At absolute effect sizes below 0.2 SD, 73 of 216 projections reversed, versus seven of 918 at or above this descriptive cutoff.",
)
earlier("G", "E")
fresh(
    "H",
    "GSE121212 training and held-out arrays, checks.py",
    "skin",
    "Psoriasis (PsO) and atopic dermatitis (AD) programs with the same leading gene were learned from different disease contrasts of the same study. Of 30 genes per program, 16 overlap for GJB2 and 18 for OAS2. Each point is a held-out array contrast for the shared genes or the remaining genes of the corresponding program, with ≥80% coverage in both the parent and plotted subset. Black segments denote medians. Some cohorts contribute to both diseases and to both programs.",
)
earlier("I", "G")
earlier("J", "H")
fresh(
    "K",
    "GEO GSE193174, checks.py",
    "references",
    "SLE minus control effects under three-gene geometric Ct normalization and three single-gene references. Estimates use complete technical duplicates. Twelve of 14 genes passed BH q < 0.05 across targets under all five tested schemes, including arithmetic mean Ct. XAF1 changed direction with the reference. The three-gene geometric formula reproduces the comparison in J.",
)
earlier("L", "I")
earlier("M", "J")
fresh(
    "N",
    "GEO GSE189022, checks.py",
    "oral",
    "Percentages with opposing signs for miRNA arms and circular versus host RNA. All combines four periodontitis specimens. PD+ and PD− each include two specimens with and without reported redondovirus infection, respectively. They share the same two controls. Percentages describe features and do not estimate between-donor uncertainty.",
)
manifest = pd.DataFrame(out, columns=["panel", "source", "data", "legend"])
assert list(manifest.panel) == ["S12" + k for k in "ABCDEFGHIJKLMN"] and all(
    Path(f).is_file() for f in manifest.data
)
manifest.to_csv("panels.tsv", sep="\t", index=False)
