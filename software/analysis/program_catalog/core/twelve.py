from draw import *
from evidence import forest

x = pd.read_csv(U / "tissue_platform.tsv", sep="\t", dtype={"dx": str})
g = x.query("q<.05").copy()
f = read(R / "tissue/data/transfers.tsv.gz").query("in_model==True")
codes = {
    **code,
    "01.05": "SSc",
    "01.06": "PM",
    "01.07": "DM",
    "01.11": "Still",
    "02.02": "UC",
    "06.01": "PsO",
    "06.06": "HS",
    "07.01": "IgAN",
}
names = {
    "Blood": "blood",
    "PBMC": "PBMC",
    "Muscle": "muscle",
    "Colon": "colon",
    "Ileum": "ileum",
    "Skin": "skin",
    "Intestine_unspecified": "gut",
    "Tubulointerstitium": "kidney",
    "Liver": "liver",
    "Gingiva": "gingiva",
}
g["site_label"] = g.dx.map(codes) + " " + g.site.map(names)


def bound(a, v, s="q"):
    a.text(
        0.98,
        1.03,
        (
            "q < 0.05"
            if v is None
            else s + " ≤ " + format(float(v), ".2g")
            if float(format(float(v), ".2g")) >= v
            else s + " ≤ " + format(float(v), ".7g")
        ),
        ha="right",
        transform=a.transAxes,
    )


p = Page("S12", 246)
L = []
a = p.panel("A", (0, 0, 104, 108), "Tissue programs at q < 0.05", (25, 10, 4, 22))
w = g.pivot(index="site_label", columns="lead", values="mean")
w = w.loc[
    w.count(axis=1).sort_values(ascending=False).index,
    w.count().sort_values(ascending=False).index[:18],
]
mat(a, w, [-1.65, 1.65], div, 68, True)
cb(p, 72, 2, 24, div, [-1.65, 1.65], [-1.5, 0, 1.5])
L.append(
    (
        "tissue_platform.tsv",
        "The 18 families with the most supported settings across diseases and tissues. Colors show mean effects in study SD units, restricted to directional partial conjunction q < 0.05. Blank means insufficient evidence or no eligible comparison. A single largest contrast represented each source. Of 1,301 eligible combinations, 139 passed BH across the full screen.",
    )
)
a = p.panel("B", (104, 0, 79, 56), "RNA and array effects", (16, 10, 4, 14))
nf(a, True)
nf(a)
t = x.dropna(subset=["cross_q"])
a.plot([-2.3, 2.3], [-2.3, 2.3], lw=0.65, c=BLUE)
a.scatter(
    t.array, t.rna, s=10, lw=0.22, edgecolors="white", c=np.where(t.cross_q < 0.05, RED, "#92B2C1")
)
bound(a, None)
a.set(xlabel="Array (SD)", ylabel="RNA (SD)")
L.append(
    (
        "tissue_platform.tsv",
        "All 465 settings with a distinct source on each platform. Red, evidence in both platforms after BH (64 settings). For each direction, take the minimum one-sided P per platform times the number of sources on it, then the larger corrected P across platforms. Double the smaller directional result. RNA uses counts or RSEM only. Axes give mean study effects.",
    )
)
a = p.panel("C", (104, 56, 79, 52), "Both platforms at q < 0.05", (21, 8, 7, 13))
b = t[t.cross_q < 0.05].groupby("lead").size().nlargest(8)
a.barh(b.index, b, color=TEAL)
a.invert_yaxis()
a.set(xlabel="Disease–tissue pairs", xticks=np.arange(0, 9, 2))
L.append(
    (
        "tissue_platform.tsv",
        "Numbers of disease and site settings passing the array and RNA conjunction criterion for selected families. Different sites may reuse donors.",
    )
)
for i, k in enumerate(["IFI44L", "S100A12", "CXCL8", "TOP2A"]):
    a = p.panel("DEFG"[i], (i * 45.75, 108, 45.75, 47), k, (19, 11, 4, 12))
    v = t[(t.cross_q < 0.05) & (t.lead == k)].sort_values("rna")
    y = np.arange(len(v))
    a.hlines(y, v.rna, v.array, color="#58758E", lw=0.65)
    a.scatter(v.array, y, c=PURPLE, s=17, lw=0)
    a.scatter(v.rna, y, c=TEAL, s=14, lw=0)
    nf(a, True)
    lab = [
        codes[r.dx]
        + {
            "Blood": " B",
            "PBMC": " P",
            "Skin": " S",
            "Colon": " C",
            "Ileum": " I",
            "Gingiva": " G",
            "Muscle": " M",
            "Tubulointerstitium": " K",
        }.get(r.site, "")
        for r in v.itertuples()
    ]
    a.set(yticks=y, yticklabels=lab, xlabel="Effect (SD)", ylim=(-0.65, len(v) - 0.35))
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(3))
    bound(a, None)
    L.append(
        (
            "tissue_platform.tsv",
            f"{k} family. Purple, microarray. Teal, sequencing. Paired assay means in supported settings, unweighted across sources. B, blood. P, PBMC. S, skin. C, colon. I, ileum. G, gingiva. M, muscle. K, kidney tubulointerstitium. Purple indicates array and teal RNA.",
        )
    )
for i, (k, title) in enumerate([("RFLNB", "RFLNB"), ("PDPN", "PDPN"), ("COL1A2", "COL1A2")]):
    a = p.panel("HIJ"[i], (61 * i, 155, 61, 46), title, (23, 11, 4, 11))
    bound(a, None)
    r = g[g.lead == k].sort_values("mean")
    a.set(
        yticks=range(len(r)),
        yticklabels=r.site_label,
        ylim=(-0.6, len(r) - 0.4),
        xlabel="Effect (SD)",
    )
    nf(a, True)
    a.tick_params(axis="y", length=0)
    for j, z in enumerate(r.itertuples()):
        b = f[(f.family == z.family) & (f.dx == z.dx) & (f.site == z.site)].sort_values("effect")
        a.scatter(
            b.effect,
            j + np.linspace(-0.25, 0.25, len(b)),
            s=12,
            c=np.where(b.assay.eq("array"), PURPLE, np.where(b.assay.eq("normalized"), GOLD, TEAL)),
            lw=0.18,
            ec="white",
        )
        a.scatter(z.mean, j, s=20, marker="D", c="#1C2D42", ec="white", lw=0.4)
    a.xaxis.set_major_locator(MaxNLocator(3))
    L.append(
        (
            R / "tissue/data/transfers.tsv.gz",
            f"{k} family. Each supported diagnosis and tissue shows all contributing studies. Black diamond, mean effect. Purple, arrays. Teal, counts or RSEM. Yellow, other normalized profiles. A program score can change with cell mixture. Separate within-context tests do not test a disease by site interaction.",
        )
    )
r = pd.read_csv(U / "controls.tsv", sep="\t", dtype={"dx": str})
r["both"] = (r.ref_q < 0.05) & (r.cross_q < 0.05) & (r.common_ref == r.common)
a = p.panel("K", (0, 201, 56, 45), "Control labels", (14, 11, 3, 12))
bound(a, None)
a.scatter(
    r.healthy,
    r.study,
    s=7,
    c=np.where(r.both, RED, np.where(r.ref_q < 0.05, BLUE, "#C2D6DC")),
    lw=0,
)
a.set(xlabel="Healthy (SD)", ylabel="Study (SD)")
nf(a, True)
nf(a)
a.xaxis.set_major_locator(MaxNLocator(3))
a.yaxis.set_major_locator(MaxNLocator(3))
L.append(
    (
        "controls.tsv",
        "Mean effects using explicitly healthy versus study-labelled control or normal references. The two-stratum test used the same directional construction as B. Of 612 settings, 75 passed BH and 26 (orange) also passed the separate platform test in the same direction. These screens reuse studies.",
    )
)
for i, (g, t) in enumerate([("TOP2A", "TOP2A"), ("CD3D", "CD3D"), ("IL1R2", "IL1R2")]):
    a = p.panel("LMN"[i], (56 + 42.3 * i, 201, 42.3, 45), t, (13.2, 11, 3.3, 11))
    bound(a, None)
    v = r[r.both & r.lead.eq(g)].sort_values("healthy")
    nf(a, True)
    a.hlines(range(len(v)), v.healthy, v.study, lw=0.8, color=BLUE)
    a.scatter(v.healthy, range(len(v)), s=22, c=TEAL, ec="white", lw=0.3)
    a.scatter(v.study, range(len(v)), s=17, c=PURPLE, marker="s", ec="white", lw=0.3)
    a.set(
        yticks=range(len(v)),
        yticklabels=v.dx.map(codes),
        ylim=(-0.65, len(v) - 0.35),
        xlabel="Effect (SD)",
    )
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(2))
    L.append(
        (
            "controls.tsv",
            f"{t} family. Circles, explicitly healthy. Squares, study reference. ADerm and PsO denote atopic and psoriatic skin. SLE and sepsis use blood. All displayed contrasts passed both screens. The diseases and anatomical sites vary together.",
        )
    )
finish(
    p,
    L,
    "血液和组织中的可复现程序具有不同方向",
    "226 个项目中，139 个疾病、组织和家族组合在两个以上来源同向变化，另做的平台联合检验有 64 项同时得到芯片与 RNA 支持。26 项同时通过平台及对照标签的分层检验。CD3D 在银屑病皮肤升高、脓毒症血液降低，IL1R2 的方向相反。",
)
record("s12")
