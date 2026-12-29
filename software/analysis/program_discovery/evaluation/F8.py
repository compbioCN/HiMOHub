from style import *
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle

p = Page("F8", height=221)
runs = json.load(open("benchmark/demo.json"))


def demo(x):
    return pd.DataFrame(runs[x]["evidence"])


def rect(ax, box, color, lines, bold=False):
    x, y, w, h = box
    ax.add_patch(Rectangle((x, y), w, h, ec=color, lw=0.7, facecolor=(*to_rgb(color), 0.12)))
    if type(lines) == str:
        lines = [lines]
    for i, l in enumerate(lines):
        ax.text(
            x + w / 2,
            y + h / 2 + (len(lines) - 1 - 2 * i) * 0.034,
            l,
            ha="center",
            va="center",
            weight="bold" if bold and i == 0 else "normal",
        )


def arrow(ax, x, y, u, v):
    ax.annotate(
        "",
        (u, v),
        (x, y),
        arrowprops=dict(
            arrowstyle="-|>", color="k", lw=0.7, shrinkB=0, shrinkA=0, mutation_scale=8
        ),
    )


ax = p.panel("A", (0, 0, 91, 56), "Indexed evidence", (4, 8, 3, 4))
ax.set_axis_off()
catalog = demo("catalog").set_index("name").records
r = read("../../cohort_design/blueprint/audit/projects")
assert catalog.registry == len(r)
n = r["项目编号"].nunique()
rect(
    ax,
    (0, 0.79, 1, 0.19),
    BLUE,
    [f"{n:,} registered projects", f"{r['原登记技术'].nunique()} assay classes"],
    True,
)
for i, (u, v, col) in enumerate(
    [
        (f"{catalog.clusters} clusters", "Cell atlas", TEAL),
        (f"{catalog.tests} modules", "Bulk RNA", PURPLE),
        (f"{catalog.spatial} genes", "Glomeruli", GOLD),
    ]
):
    x = i * 0.345
    rect(ax, (x, 0.425, 0.31, 0.22), col, [v, u], True)
    arrow(ax, x + 0.155, 0.785, x + 0.155, 0.655)
    arrow(ax, x + 0.155, 0.415, x + 0.155, 0.285)
rect(
    ax,
    (0, 0.06, 1, 0.21),
    BLUE,
    ["Read-only evidence query", "Estimates, study IDs and data version"],
    True,
)
ax = p.panel("B", (92, 0, 91, 56), "SLE project registry", (26, 9, 6, 13))
a = demo("disease 01.02")
d = a.groupby("assay").project.nunique().sort_values(ascending=False)
vals = d.iloc[:6].values.tolist() + [int(d.iloc[6:].sum())]
ys = np.arange(len(vals))
ax.barh(ys, vals, color=[BLUE, PURPLE, TEAL, PAL[3], LINE["MonoMac"], PAL[5], PAL[1]], height=0.72)
ax.set_yticks(
    ys, labels=["Array", "GWAS", "Bulk RNA", "Methylation", "Single cell", "Small RNA", "Other"]
)
ax.tick_params(axis="y", length=0)
ax.set_ylim(6.55, -0.65)
ax.set_xlim(0, 35)
for i, z in enumerate(vals):
    ax.text(z + 0.6, i, str(z), va="center")
ax.set_xlabel("Projects")
ax = p.panel("C", (0, 56, 91, 55), "Monocytes and macrophages", (16, 9, 4, 13))
d = demo("lineage MonoMac")
d["key"] = d.markers.str.contains("C1QC")
d.to_csv("benchmark/myeloid.tsv", sep="\t", index=False)
for flag, col in [(False, LINE["MonoMac"]), (True, RED)]:
    z = d[d.key == flag]
    ax.scatter(z.n / 1000, z.projects, s=24, c=col, edgecolors="black", lw=0.4)
for key, tag, offset in [
    ("05", "C1QA+ 05", (-40, 4)),
    ("01", "VCAN+ 01", (-43, -12)),
    ("13", "LYVE1+ 13", (-52, -14)),
    ("02", "FABP4+ 02", (-10, -14)),
]:
    a = d[d.cluster == "MonoMac." + key].iloc[0]
    ax.annotate(
        tag,
        (a.n / 1000, a.projects),
        xytext=offset,
        textcoords="offset points",
        arrowprops=dict(arrowstyle="-", color="black", lw=0.5, shrinkA=1, shrinkB=3),
    )
ax.set_xscale("log")
ax.set_ylim(32, 268)
ax.set_xlim(10, 1010)
logticks(
    ax.xaxis, [10, 25, 50, 100, 250, 500, 1000], ["10", "25", "50", "100", "250", "500", "1,000"]
)
ax.set_xlabel("Profiles (thousands)")
ax.set_ylabel("Contributing projects")
ax = p.panel("D", (92, 56, 91, 55), "Lupus nephritis glomeruli", (16, 9, 6, 13))
d = read(ROOT / "assay_comparisons/spatial/LN_glomerulus")
assert len(d) == catalog.spatial
hot = ["C1QB", "C1QC"]
sig = (d.fdr_Xenium < 0.05) & (d.fdr_DSP < 0.05)
grid(ax)
ax.axhline(0, ls="--", c="black", lw=0.55, zorder=0)
for z, col, lab in [
    (d[~sig], PAL[15], "Other"),
    (d[sig], PURPLE, "Both q < 0.05"),
    (d[d.gene.isin(hot)], RED, None),
]:
    ax.scatter(z.effect_Xenium, z.effect_DSP, s=9 if len(z) > 30 else 16, c=col, lw=0, label=lab)
for gene, offset in [("C1QB", (6, 3)), ("C1QC", (-8, -14))]:
    a = demo("spatial " + gene).iloc[0]
    ax.annotate(
        gene,
        (a.effect_Xenium, a.effect_DSP),
        xytext=offset,
        textcoords="offset points",
        arrowprops=dict(arrowstyle="-", color="black", lw=0.5, shrinkA=1, shrinkB=2),
    )
ax.set_xlim(-3.1, 4.25)
ax.set_ylim(-1.3, 3.2)
ax.set_xlabel("Xenium (log2 fold change)")
ax.set_ylabel("DSP (log2 difference)")
legend(ax, "upper left")
ax = p.panel("E", (0, 111, 91, 54), "SLE blood module with C1QB and C1QC", (24, 9, 4, 14))
module = "0102_Blood_12"
for ge in hot:
    assert module in demo("marker " + ge).module.values
d = demo("transfer " + module)
d = d.sort_values(
    ["split", "project"],
    key=lambda x: x.map({"discovery": 0, "cross": 1, "within": 1}) if x.name == "split" else x,
)
d.to_csv("benchmark/C1Q.tsv", sep="\t", index=False)
grid(ax)
forest(ax, d.iloc[:1], [0], PURPLE)
forest(ax, d.iloc[1:], np.arange(1, len(d)), TEAL)
ax.set_yticks(np.arange(len(d)), labels=d.project.str.split("/").str[-1])
ax.set_xlim(-0.9, 3.1)
ax.set_ylim(len(d) - 0.5, -0.5)
ax.axhline(0.5, c="black", lw=0.4)
ax.set_xlabel("SLE − reference (SD)")
ax = p.panel("F", (92, 111, 91, 54), "Reanalysis by source omission", (25, 9, 10, 14))
left = []
for k, r in runs.items():
    if k.split()[0] not in ["mean", "recompute"]:
        continue
    label = "All tests" if k.startswith("mean") else k.split()[-1]
    n, b, lo, hi = r["value"]
    units = sum(x["n1"] + x["n0"] for x in r["evidence"])
    left.append(dict(omitted=label, n=n, effect=b, lo=lo, hi=hi, units=units))
d = pd.DataFrame(left)
d.to_csv("benchmark/omission.tsv", sep="\t", index=False)
grid(ax)
forest(ax, d.iloc[:1], [0], PURPLE)
forest(ax, d.iloc[1:], np.arange(1, len(d)), TEAL)
ax.set_yticks(np.arange(len(d)), labels=d.omitted)
for i, r in d.iterrows():
    ax.text(1.84, i, str(r.units), va="center")
ax.set_xlim(-0.08, 1.8)
ax.set_ylim(len(d) - 0.5, -0.5)
ax.axhline(0.5, c="black", lw=0.4)
ax.set_xlabel("Mean test effect (SD)")
ax = p.panel("G", (0, 165, 91, 56), "Rule-based query execution", (4, 8, 4, 3))
ax.set_axis_off()
rect(ax, (0, 0.82, 1, 0.17), PURPLE, "Recompute 0102_Blood_12 without GSE72326")
arrow(ax, 0.5, 0.81, 0.5, 0.734)
rect(ax, (0, 0.54, 1, 0.185), BLUE, "Parse module and check source eligibility")
for x, tag, col in [(0, "Exclude training set", TEAL), (0.53, "Omit GSE72326", GOLD)]:
    arrow(ax, x + 0.235, 0.531, x + 0.235, 0.436)
    rect(ax, (x, 0.26, 0.47, 0.17), col, tag)
    arrow(ax, x + 0.235, 0.253, x + 0.235, 0.17)
ex = d[d.omitted == "GSE72326"].iloc[0]
rect(
    ax,
    (0, 0.005, 1, 0.155),
    PURPLE,
    f"{ex.n} sources   |   {ex.effect:.2f} SD   |   95% CI {ex.lo:.2f} to {ex.hi:.2f}",
    True,
)
ax = p.panel("H", (92, 165, 91, 56), "Internal query tests", (25, 9, 6, 14))
z = read("benchmark/observations")
profiles = ["literal", "lookup", "search", "full"]
counts = z[z.rep == 0].groupby("profile").correct.sum().loc[profiles]
ax.set_xlim(0, 120)
ax.set_xticks(np.arange(0, 121, 20))
ax.set_ylim(3.56, -0.56)
ax.set_yticks(range(4), labels=["Literal", "Lookup", "Sign search", "All tools"])
ax.barh(range(4), [120] * 4, height=0.65, color=PAL[2])
ax.barh(range(4), counts, height=0.65, color=[PAL[1], PAL[15], TEAL, GOLD])
for i, n in enumerate(counts):
    ax.text(n - 2, i, str(n), ha="right", va="center", weight="bold")
ax.set_xlabel("Correct tasks out of 120")
ax.tick_params(axis="y", length=0)
p.save()
write(
    "F8",
    [
        (
            "build.py",
            "release/provenance.tsv",
            "Selected evidence tables in the read-only release. The registration layer includes 3,142 unique project identifiers across 25 assay labels. Individual tables have distinct analytical denominators.",
        ),
        (
            "Disease query 01.02",
            "benchmark/demo.json",
            "SLE registration counts are grouped by original assay. Single cell includes nuclei. Registration alone does not establish eligibility for a contrast.",
        ),
        (
            "reference atlas analysis_clusters",
            "benchmark/myeloid.tsv",
            "All 17 monocyte and macrophage clusters across the named atlas. Labels give selected marker names and cluster numbers. The red point denotes MonoMac.05, which includes C1QB and C1QC among its annotation markers.",
        ),
        (
            "GEO GSE294965 and GSE263909",
            "../../assay_comparisons/spatial/LN_glomerulus.tsv",
            "Glomerular lupus nephritis contrasts in Xenium (19 versus 6 patient samples) and digital spatial profiling (DSP, 4 versus 4 patients). Purple points meet separate 5% FDR criteria in both studies. C1QB and C1QC are highlighted in red. These data do not assign the spatial signal to a specific cell type.",
        ),
        (
            "Transfer query 0102_Blood_12",
            "benchmark/C1Q.tsv",
            "The 15-gene SLE blood module includes C1QB and C1QC. GSE61635 is the discovery study, followed by five distinct validation sources. Points show study-specific coefficients with HC3 95% t intervals in within-study SD units.",
        ),
        (
            "Mean and omission queries 0102_Blood_12",
            "benchmark/omission.tsv",
            "The first row averages all five validation estimates. Each subsequent row omits the named source. Intervals use the between-source SD and Student t distribution with k minus one degrees of freedom. Right labels give retained sample counts.",
        ),
        (
            "hub.py",
            "benchmark/demo.json",
            "An example of constrained English dispatch, parameter checks and recomputation. The tool omits the discovery study and GSE72326 before calculating the four-source mean. The response includes the retained projects and release digest.",
        ),
        (
            "evaluate.py",
            "benchmark/observations.tsv",
            "The same 120 internal template-based tests were run with literal commands, flexible lookup, lookup plus sign search and all tools. A pass requires the expected status, returned value and source set. This is a deterministic software test without a language model or external user assessment.",
        ),
    ],
)
