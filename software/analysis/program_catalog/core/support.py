from draw import *
from pairs import x, z

d = readx("paired_anatomy.tsv")
links = readx("links.tsv")
p = Page("S1", 245)
labels = [k for k in code]
m = read(D / "models.tsv")
m["smaller"] = m[["case", "ref"]].min(axis=1)
arms = readx("linkage.tsv").sort_values("profiles", ascending=False).head(16)
A = p.panel("A", (0, 0, 60, 78), "Donor codes", (23, 9, 5, 13))
A.barh(arms.organ, arms.codes, color=TEAL)
A.invert_yaxis()
A.set(xlabel="Codes per site", xticks=[0, 500, 1000])
B1 = p.panel("B", (60, 0, 45, 78), "Source groups", (5, 9, 4, 13))
B1.barh(arms.organ, arms.sources, color=PURPLE)
B1.invert_yaxis()
B1.set(yticks=[], xlabel="Groups")
C = p.panel("C", (105, 0, 78, 78), "Case and reference", (17, 10, 4, 14))
m = m[m.cluster == "Total"]
for i, k in enumerate(labels):
    h = m[m.dx == k]
    for j, r in enumerate(h.itertuples()):
        yy = i + (j - (len(h) - 1) / 2) * 0.2
        C.plot([r.case, r.ref], [yy, yy], c="#7793B9", lw=0.7)
        C.scatter([r.case, r.ref], [yy, yy], s=17, c=[RED, BLUE], lw=0.25, ec="white", zorder=3)
C.set_xscale("log")
C.set(
    yticks=range(16),
    yticklabels=[code[k] for k in labels],
    xticks=[5, 20, 100, 500],
    xticklabels=[5, 20, 100, 500],
    xlabel="Donors",
)
C.invert_yaxis()
key(C, ["Case", "Ref."], [RED, BLUE], 2, (0.77, 1.00))
a = p.panel("D", (0, 78, 90, 73), "Donor models", (19, 10, 4, 17))
cb(p, 55, 80, 26, seq, [0, 3], [0, 1, 2, 3])
m = read(D / "models.tsv")
r = (
    m[~m.cluster.str.contains(r"\.") & m.cluster.ne("Total")]
    .groupby(["dx", "cluster"])
    .block.nunique()
    .unstack()
)
r = r.reindex(labels, columns=r.count().sort_values(ascending=False).index[:14]).rename(
    index=code, columns=short
)
mat(a, r, [0, 3], seq, 64, True)
a = p.panel("E", (90, 78, 93, 73), "Matched anatomy", (28, 10, 3, 17))
cb(p, 150, 80, 23, div, [-25, 25], [-25, 0, 25])
m = d.pivot(index=["pair", "n"], columns="lineage", values="delta")
m.index = [s.replace(" / ", "–") + (str(j) if s == "Blood / CSF" else "") for s, j in m.index]
r = m[m.abs().mean().nlargest(13).index].rename(columns=short)
mat(a, r, [-25, 25], div, 60, True)
signif = d.pivot(index=["pair", "n"], columns="lineage", values="q")
signif.index = m.index
for ii, lab in enumerate(r.index):
    for jj, col in enumerate(m.abs().mean().nlargest(13).index):
        if signif.loc[lab, col] < 0.05:
            a.text(
                jj,
                ii,
                "*",
                ha="center",
                va="center",
                size=10,
                weight="bold",
                path_effects=[pe.withStroke(linewidth=1.15, foreground="white")],
            )
ln = [
    ("Blood / CSF", "NK"),
    ("Lung / Nose", "MonoMac"),
    ("Blood / Ileum", "T"),
    ("Ileum / Rectum", "T"),
    ("Blood / Colon", "Plasma"),
    ("Blood / Ileum", "Plasma"),
    ("Colon / Ileum", "Epithelial"),
    ("Lung / Nose", "Epithelial"),
]
L = [
    (
        "linkage.tsv",
        "Distinct source-coded donors with retrievable counts across the 16 largest anatomical groups by profile count. Donor codes may occur in multiple tissues and do not define a global patient ID.",
    ),
    ("linkage.tsv", "Distinct source groups for the anatomical groups in A."),
    (
        D / "models.tsv",
        "Case and reference donors per whole-sample contrast. CD includes separate ileal preparations, and several contrasts share donors. AD denotes Alzheimer disease and ADerm denotes atopic dermatitis.",
    ),
    (
        D / "models.tsv",
        "Number of source groups with eligible donor-level comparisons in each disease and broad class. Blank cells have no eligible contrast.",
    ),
    (
        "paired_anatomy.tsv",
        "Mean within-donor difference in captured cell share in percentage points, second site minus first. CSF5 and CSF11 denote the two CSF cohorts by donor count. Colors saturate at ±25. Asterisks denote two-sided paired Wilcoxon BH q < 0.05 across 264 tests. Thirteen largest mean absolute shifts. All named cells contribute to the denominator.",
    ),
]
for i, (k, l) in enumerate(ln[:4]):
    row = d[(d.pair == k) & (d.lineage == l)].sort_values("n").iloc[-1]
    f, s = k.split(" / ")
    v = z.loc[row.project].xs("cell", level="modality")[l].unstack()[[f, s]].dropna()
    assert len(v) == row.n and row.q < 0.05, (row, len(v))
    t = "FGHIJKLM"[i]
    a = p.panel(
        t,
        (45.75 * (i % 4), 151 + 47 * (i // 4), 45.75, 47),
        short(l) + " cells" if l in ["NK", "T", "Plasma"] else short(l),
        (12, 10, 2, 9),
    )
    if i % 4 == 0:
        a.set_ylabel("Share (%)", size=9)
    a.plot([0, 1], v.T.values, lw=0.6, color=LINE[l], alpha=max(0.13, 1 / len(v) ** 0.45))
    a.plot([0, 1], v.mean().values, c="#263547", lw=1.5, marker="o")
    a.set(xlim=(-0.25, 1.25), xticks=[0, 1], xticklabels=[f, s])
    a.yaxis.set_major_locator(MaxNLocator(3))
    a.text(0.99, 1.025, f"n = {len(v)}   q = {row.q:.2g}", transform=a.transAxes, ha="right")
    L.append(
        (
            "paired_anatomy.tsv",
            f"{row.project}. Matched donor share of {l}, {s} versus {f}. Mean shift {row.delta:+.2f} percentage points, two-sided Wilcoxon BH q = {row.q:.2g} across 264 tests. Lines join sites, dark line gives means. At least 100 named cells per site and five donors per project. Composition describes recovered cells.",
        )
    )
joint = readx("abundance_joint.tsv")
xx = readx("abundance_by_source.tsv")
for j, (tech, name) in enumerate([("cell", "Cells"), ("nucleus", "Nuclei")]):
    a = p.panel("JK"[j], (51 * j, 198, 51, 47), name, (13, 8, 4, 13))
    toy = joint[joint.modality == tech]
    a.scatter(
        toy.median_r,
        -np.log10(toy.q),
        s=7,
        color=np.where(toy.q > 0.05, "#C1D2DC", np.where(toy.direction > 0, RED, BLUE)),
        alpha=0.9,
        lw=0,
    )
    a.axhline(-np.log10(0.05), ls=":", color="black", lw=0.55)
    a.set(xlabel="Median partial r", ylabel="−log10 q", xticks=[-0.6, 0, 0.6], xlim=(-1, 1))
    L.append(
        (
            "abundance_joint.tsv",
            name
            + ". Subtype shares within distinct parent classes. The dashed line marks BH q = 0.05 over 2,558 two-source directional partial conjunction tests. Orange and blue denote positive and negative replicated associations. The x-axis summarizes all source estimates.",
        )
    )
for j, (one, two, tit) in enumerate(
    [("MonoMac.07", "T.14", "IFIT1+ MNP / T"), ("B.06", "T.02", "Naive-like B / T")]
):
    a = p.panel("LM"[j], (102 + j * 40.5, 198, 40.5, 47), tit, (5, 11, 4, 13))
    y = xx[(xx.left == one) & (xx.right == two)].sort_values("r")
    q = joint[(joint.left == one) & (joint.right == two)].q.iloc[0]
    low, hi = np.tanh(
        np.arctanh(y.r.values) + np.array([[-1], [1]]) * 1.96 / np.sqrt(y.df.values - 1)
    )
    a.hlines(np.arange(len(y)), low, hi, lw=1, color=BLUE)
    a.scatter(y.r, np.arange(len(y)), s=11, c=TEAL, ec="black", lw=0.22, zorder=3)
    nf(a, True)
    a.set(
        xlim=(-0.55, 1.1),
        xticks=[-0.5, 0, 0.5, 1],
        xticklabels=["−.5", "0", ".5", "1"],
        yticks=[],
        xlabel="Partial r",
    )
    a.text(0.5, 1.04, f"q = {q:.2g}", ha="center", transform=a.transAxes)
    L.append(
        (
            "abundance_by_source.tsv",
            f"{one} and {two}. Each row represents one of {len(y)} sources. Points are correlations of within-class log odds ranks conditional on diagnosis, reference, treatment and total and parent depths. Lines show approximate 95% Fisher intervals. q tests recurrence in at least two source groups.",
        )
    )
finish(
    p,
    L,
    "两类干扰素高表达亚群在不同来源中同步增减",
    "跨来源检验 2,558 对相对丰度，单细胞 14 对、单核 26 对通过校正。IFIT1⁺ 单核细胞与 IFIT1⁺ 初始样 T 细胞各自在大类中的占比，在 9 个来源均呈正相关，中位偏相关 0.672，重复性检验 q = 1.92×10⁻⁶。",
)
record("s1")
