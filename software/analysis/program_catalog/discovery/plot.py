from transfer import *

sys.path.insert(0, str(root))
from himofig import Page, LINE, PURPLE, TEAL, GOLD, BLUE, RED, mpl
from matplotlib.colors import LinearSegmentedColormap as Cmap
from matplotlib.lines import Line2D

cm = Cmap.from_list("d", ["#276D9F", "#92C7E3", "#FAFAF6", "#F6B677", "#C53E35"])
rows = []
stats = []
results = []


def panel(p, k, box, ttl, pad, f, method, text):
    rows.append([p.name, p.name + k, "discovery/" + f, text])
    stats.append([p.name + k, method, "discovery/" + f, text])
    return p.panel(k, box, ttl, pad)


def scale(p, x, y, w, m, txt):
    a = p.sub((x, y, w, 1.8))
    c = p.fig.colorbar(
        mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-m, m), cmap=cm),
        cax=a,
        orientation="horizontal",
        ticks=[-m, 0, m],
    )
    c.outline.set_visible(False)
    a.tick_params(length=0, pad=0.4)
    p.fig.text((x - 4) / p.w, 1 - (y + 1.6) / p.h, txt, ha="right", va="center")


def heat(a, z, index, columns, vals, q, xi, yi, nx, ny, m, rot=56):
    v = z.pivot(index=index, columns=columns, values=vals).reindex(index=yi, columns=xi)
    s = z.pivot(index=index, columns=columns, values=q).reindex(index=yi, columns=xi)
    a.set_facecolor("#E8E5E1")
    a.pcolormesh(
        np.arange(len(xi) + 1) - 0.5,
        np.arange(len(yi) + 1) - 0.5,
        v.values,
        cmap=cm,
        vmin=-m,
        vmax=m,
        edgecolor="white",
        lw=0.48,
    )
    r, c = np.where(s.values < 0.05)
    a.scatter(c, r, s=8, c="black", edgecolors="white", lw=0.4)
    a.invert_yaxis()
    a.set_yticks(range(len(yi)), ny)
    a.set_xticks(
        range(len(xi)), nx, rotation=rot, ha="right" if rot else "center", rotation_mode="anchor"
    )
    a.tick_params(length=0, pad=1.6)
    for s in a.spines.values():
        s.set_visible(False)


def forest(a, r, labels, ct, xlabel, qlabel=True):
    n = len(r)
    a.set_ylim(n - 0.5, -0.5)
    a.axvline(0, c="black", lw=0.65, ls=":")
    for i, (v, col) in enumerate(zip(r.itertuples(), ct)):
        a.hlines(i, v.lo, v.hi, color=col, lw=1.25)
        a.plot(v.effect, i, "o", ms=4, mew=1, mfc=col if v.q < 0.05 else "white", mec=col)
        if qlabel:
            q = ("%.0e" % v.q).replace("e-0", "e-") if v.q < 0.001 else ("%.3f" % v.q)
            a.text(1.03, i, "q=" + q, ha="left", va="center", transform=a.get_yaxis_transform())
    a.set_yticks(range(n), labels)
    a.set_xlabel(xlabel)
    a.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4, min_n_ticks=2))
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)


def named(z):
    return z.assign(setting=z.dx + " " + z.site)


R = named(get("replicated.tsv").query("kind=='Full'"))
T = named(
    get("transfers.tsv.gz")
    .query("kind=='Full'")
    .sort_values(["size", "idx"], ascending=[False, True])
    .drop_duplicates(["family", "dx", "site", "block"])
)
pan = get("pan.tsv")
genes = named(get("gene_recurrence.tsv"))
cell = get("lineages.tsv")
res = get("resolution.tsv").query("source=='0e5c75_ileum'")
trial = get("trial.tsv")
grad = get("gradient.tsv")
anchors = {
    "01.02 Blood": "SLE blood",
    "01.04 Blood": "SjD blood",
    "01.05 Blood": "SSc blood",
    "09.01 Blood": "Sepsis blood",
    "03.02 Blood": "COPD blood",
    "01.07 Muscle": "DM muscle",
    "01.05 Skin": "SSc skin",
    "06.01 Skin": "PsO skin",
    "06.02 Skin": "AD skin",
    "06.06 Skin": "HS skin",
    "01.01 Synovium": "RA synovium",
    "08.01 Gingiva": "PD gingiva",
    "02.01 Ileum": "CD ileum",
    "02.01 Colon": "CD colon",
    "02.02 Colon": "UC colon",
    "02.02 Intestine_unspecified": "UC gut",
}


def fid(ks):
    return ["PF%03d" % k for k in ks]


def namesof(ks):
    return [short[x] for x in ks]


rep = "Directional partial conjunction for replication in at least two source groups, with BH correction over all eligible program by diagnosis and site tests."
ols = "Donor pseudobulk HC3 regression with available covariates, log cell count and log mapped depth, followed by BH correction."
CI = " Lines show 95% intervals. Filled symbols indicate q < 0.05."
mark = " Dots denote BH q < 0.05. Beige cells lack eligible tests."
unit = "Change in log2(CPM + 1)"
sn = ["Epithelium", "Goblet", "Enterocyte"]
sub = ["Epithelial", "Epithelial.10", "Epithelial.11"]


def page1():
    p = Page("S13", 247)
    idx = pan.query("kind=='Full' and q<.05").family.to_list()
    xc = list(anchors)
    a = panel(
        p,
        "A",
        (0, 0, 125, 81),
        "Shared responses in tissue",
        (34, 11, 1.8, 23),
        "replicated.tsv",
        rep,
        "Median standardized differences from study references across source groups. The 11 programs pass the across-system test in B. Program names describe discovery signatures and do not assign tissue changes to particular cell types. Columns show selected disease sites. UC gut refers to an unspecified intestinal segment."
        + mark,
    )
    heat(
        a, R, "family", "setting", "median", "q", xc, idx, list(anchors.values()), namesof(idx), 1.5
    )
    scale(p, 97, 2.3, 24, 1.5, "SD   • q < 0.05")
    a = panel(
        p,
        "B",
        (125, 0, 58, 81),
        "Across systems",
        (6, 11, 3, 23),
        "pan.tsv",
        "Nested directional partial conjunction across diagnoses, disease systems and anatomical groups.",
        "Rows align with A. Each signature requires repeated support from at least three disease systems and two anatomical groups. Circles use all mapped genes. Diamonds use genes unique to a program, where at least four remain. The dotted line marks q = 0.05.",
    )
    for y in range(len(idx)):
        a.axhline(y, c="#D8E1EB", lw=0.65, zorder=-2)
    for k, color, shape in [("Full", BLUE, "o"), ("Unique", RED, "D")]:
        x = -np.log10(pan[pan.kind == k].set_index("family").q.reindex(idx))
        a.scatter(
            x, np.arange(len(x)), c=color, s=17, marker=shape, lw=0.4, edgecolor="white", label=k
        )
    a.axvline(-np.log10(0.05), c="black", lw=0.65, ls=":")
    a.set(
        yticks=[],
        ylim=(len(idx) - 0.5, -0.5),
        xlim=(-0.7, 12),
        xticks=[0, 4, 8, 12],
        xlabel="−log10 q",
    )
    a.spines["left"].set_visible(False)
    a.legend(
        loc="upper center",
        bbox_to_anchor=(0.49, -0.28),
        ncol=2,
        handlelength=1,
        columnspacing=0.65,
        borderpad=0,
    )
    foc = R.query("family=='PF068' and q<.05").sort_values("median", ascending=False)
    a = panel(
        p,
        "C",
        (0, 81, 93, 62),
        "Vascular response genes",
        (23, 11, 2, 17),
        "gene_recurrence.tsv",
        "Two-source directional partial conjunction at gene level, followed by BH correction.",
        "Median differences in the six signature genes across nine replicated sites, standardized separately within each cohort."
        + mark,
    )
    heat(
        a,
        genes,
        "setting",
        "gene",
        "median",
        "q",
        gs["PF068"],
        foc.setting,
        gs["PF068"],
        [anchors[v] for v in foc.setting],
        1.5,
    )
    scale(p, 68, 83.4, 21, 1.5, "SD")
    a = panel(
        p,
        "D",
        (93, 81, 90, 62),
        "Vascular response across studies",
        (23, 11, 4, 12),
        "transfers.tsv.gz",
        rep,
        "Individual source estimates and medians for the nine sites in C. The largest contrast represents each source within a site. The partial conjunction q values are in replicated.tsv.",
    )
    rng = np.random.default_rng(12)
    for i, v in enumerate(foc.itertuples()):
        z = T[(T.family == v.family) & (T.setting == v.setting)]
        a.scatter(
            z.effect,
            i + rng.uniform(-0.20, 0.20, len(z)),
            s=11,
            c=TEAL,
            alpha=0.88,
            lw=0.2,
            ec="white",
        )
        a.plot(v.median, i, "D", ms=3.5, c="black")
    a.set_yticks(range(len(foc)), [anchors[v] for v in foc.setting])
    a.invert_yaxis()
    a.set_xlabel("Difference (SD)")
    a.axvline(0, c="black", lw=0.6, ls=":")
    a = panel(
        p,
        "E",
        (0, 143, 93, 53),
        "Changes within cell lineages",
        (33, 8, 19, 12),
        "lineages.tsv",
        ols,
        "The first five rows show Crohn disease in IBDverse ileum. Vascular response and RFLNB epithelium are measured in epithelium, matrix turnover in fibroblasts, and OSM / HBEGF and vascular ECM in monocytes and macrophages. The last row shows PKHD1L1-associated vascular identity in skin endothelium in atopic dermatitis (11 cases, 6 references). Each estimate compares cases with study references in that lineage."
        + CI,
    )
    r = []
    for cl, f in zip(
        ["Epithelial", "Epithelial", "Fibroblast", "MonoMac", "MonoMac"], fid([68, 30, 19, 75, 60])
    ):
        r.append(
            cell[
                (cell.source == "0e5c75_ileum")
                & (cell.lineage == cl)
                & (cell.other == "none")
                & (cell.family == f)
            ].iloc[0]
        )
    r.append(
        cell[
            (cell.source == "b0ef44_skin")
            & (cell.lineage == "Endothelial")
            & (cell.other == "none")
            & (cell.family == "PF039")
        ].iloc[0]
    )
    v = pd.DataFrame(r)
    forest(a, v, namesof(v.family), [LINE[x] for x in v.lineage], unit)
    a = panel(
        p,
        "F",
        (93, 143, 90, 53),
        "Ileal epithelial subtypes",
        (21, 11, 2, 16),
        "resolution.tsv",
        ols,
        "Donor changes in log2(CPM + 1) for all ileal epithelium, MUC2+ goblet cells and FABP2+ absorptive enterocytes. The two named subtypes are nested in the epithelial population."
        + mark,
    )
    v = gs["PF068"] + ["CLDN8", "GUCA2B", "CUBN"]
    heat(a, res, "cell", "feature", "effect", "q", v, sub, v, sn, 1.5)
    scale(p, 158, 145.2, 21, 1.5, "Δ log2")
    for i, (f, col) in enumerate(zip(fid([68, 30]), [RED, BLUE])):
        a = panel(
            p,
            "GH"[i],
            (91.5 * i, 196, 91.5, 51),
            names[f],
            (20, 9, 19, 12),
            "resolution.tsv",
            ols,
            "In IBDverse, cases and references contribute 77 and 197 epithelial profiles, 77 and 189 MUC2+ goblet profiles, and 64 and 168 FABP2+ enterocyte profiles. A profile pools named cells within each donor."
            + CI,
        )
        forest(a, res[res.feature == f].set_index("cell").loc[sub], sn, [col] * 3, unit)
    p.save()
    results.append(
        [
            "S13",
            "从组织共有反应定位到回肠上皮",
            "274 个 bulk 比较中，11 个程序在至少三类疾病系统和两个解剖区域中呈重复升高。Vascular inflammatory response 在 9 个疾病部位重复升高。Crohn 回肠的 MUC2+ 杯状细胞和 FABP2+ 吸收性肠细胞中该程序均增强，RFLNB-associated epithelial identity 同时下降。两种亚群中 CLDN8、GUCA2B 和 CUBN 均下降。",
        ]
    )


def page2():
    p = Page("S14", 247)
    a = panel(
        p,
        "A",
        (0, 0, 95, 73),
        "Inflammation and matrix",
        (32, 11, 2, 20),
        "replicated.tsv",
        rep,
        "Median differences across source groups for gut and skin disease. CD denotes Crohn disease, UC ulcerative colitis, PsO psoriasis, AD atopic dermatitis and SSc systemic sclerosis."
        + mark,
    )
    focus = ["02.01 Ileum", "02.01 Colon", "02.02 Colon", "06.01 Skin", "06.02 Skin", "01.05 Skin"]
    sel = fid([4, 11, 68, 75, 6, 7, 30, 82, 19, 74, 44, 60])
    heat(
        a,
        R,
        "family",
        "setting",
        "median",
        "q",
        focus,
        sel,
        [anchors[v] for v in focus],
        namesof(sel),
        1.5,
    )
    scale(p, 70, 2.3, 21, 1.5, "SD")
    a = panel(
        p,
        "B",
        (95, 0, 88, 73),
        "Reversals between gut and skin",
        (12, 15, 3.5, 20),
        "reversals.tsv.gz",
        "Two-direction conjunction of replicated increases and decreases in different anatomical regions. BH over 41,995 eligible program by setting-pair tests.",
        "Each point is the largest eligible contrast in one source group within each diagnosis and site. Bars show medians. Both programs rise in UC colon and fall in psoriatic skin.",
    )
    rev = get("reversals.tsv.gz")
    rng = np.random.default_rng(4)
    for i, f in enumerate(fid([44, 60])):
        q = rev[
            (rev.family == f)
            & (rev.dx1 == "02.02")
            & (rev.site1 == "Colon")
            & (rev.dx2 == "06.01")
            & (rev.site2 == "Skin")
        ].q.item()
        a.text(i, 1.05, "q = %.4f" % q, ha="center", transform=a.get_xaxis_transform())
        for s, off, c, lab in [
            ("02.02 Colon", -0.21, RED, "UC colon"),
            ("06.01 Skin", 0.21, BLUE, "PsO skin"),
        ]:
            y = T[(T.family == f) & (T.setting == s)].effect
            a.scatter(
                i + off + rng.uniform(-0.115, 0.115, len(y)),
                y,
                s=15,
                c=c,
                alpha=0.87,
                lw=0.3,
                edgecolor="white",
                label=lab if i == 0 else None,
            )
            a.hlines(y.median(), i + off - 0.145, i + off + 0.145, lw=1.8, color="black")
    a.axhline(0, c="black", lw=0.6, ls=":")
    a.set_xticks([0, 1], ["CST6 / PDLIM3", "Vascular ECM"])
    a.set(xlim=(-0.49, 1.49), ylabel="Difference (SD)")
    a.legend(
        loc="upper center",
        bbox_to_anchor=(0.46, -0.22),
        ncol=2,
        borderpad=0,
        handlelength=1,
        columnspacing=0.9,
    )
    a = panel(
        p,
        "C",
        (0, 73, 91, 57),
        "Matrix change during treatment",
        (23, 9, 18, 12),
        "trial.tsv",
        "Paired t tests with BH across 224 longitudinal comparisons.",
        "Perivascular matrix organization in paired tissue samples. In descending order, psoriasis after 4 weeks of ixekizumab (n = 27), 12 weeks of secukinumab (n = 33) and 12 weeks of brodalumab (n = 33), UC after 6 weeks of golimumab (n = 42) and CD after 8 weeks of ustekinumab (n = 67). Changes use baseline SD units. Active arms only."
        + CI,
    )
    v = (
        trial[(trial.test == "active") & (trial.family == "PF060")]
        .set_index("dx")
        .loc[["Ixe", "Sec", "Bro", "UC", "CD"]]
    )
    forest(
        a,
        v,
        ["PsO, Ixe", "PsO, Sec", "PsO, Bro", "UC, Gol", "CD, Ust"],
        [BLUE] * 3 + [RED, TEAL],
        "Follow-up − baseline (SD)",
    )
    a = panel(
        p,
        "D",
        (91, 73, 92, 57),
        "Secukinumab versus placebo",
        (30, 9, 18, 12),
        "trial.tsv",
        "Welch tests of change with BH over 150 controlled comparisons.",
        "At week 12, 33 treated and 22 placebo participants with paired lesion biopsies contributed to the analysis. The outcome uses baseline SD units. The corresponding perivascular matrix treatment contrasts in UC and CD did not pass adjustment."
        + CI,
    )
    f = fid([60, 44, 48, 4, 11, 6])
    v = trial[(trial.test == "controlled") & (trial.dx == "Sec")].set_index("family").loc[f]
    forest(a, v, namesof(f), [TEAL] * 3 + [PURPLE] * 3, "Difference in change (SD)")
    for i, f in enumerate(fid([68, 30])):
        a = panel(
            p,
            "EF"[i],
            (91.5 * i, 130, 91.5, 61),
            names[f],
            (21, 9, 19, 12),
            "gradient.tsv",
            ols,
            "IBDverse ileum. U and I indicate uninflamed and inflamed samples from different Crohn disease donors, each relative to study references. Adjacent rows use the same cell annotation. Epi denotes all epithelium, Goblet denotes MUC2+ goblet cells and Abs denotes FABP2+ enterocytes. Each model is fit to donors with eligible abundance and depth."
            + CI,
        )
        t = pd.MultiIndex.from_product([sub, ["Uninflamed", "Inflamed"]])
        v = grad[grad.family == f].set_index(["cell", "test"]).loc[t]
        forest(
            a,
            v,
            [n + " " + j for n in ["Epi", "Goblet", "Abs"] for j in ["U", "I"]],
            [BLUE, RED] * 3,
            unit,
        )
        for y in [1.5, 3.5]:
            a.axhline(y, color="#CDD9E2", lw=0.46)
    a = panel(
        p,
        "G",
        (0, 191, 91, 56),
        "Inflamed versus uninflamed ileum",
        (31, 9, 18, 12),
        "gradient.tsv",
        ols,
        "Within Crohn disease, RFLNB-associated epithelial identity was measured in all epithelium, MUC2+ goblet cells and FABP2+ enterocytes. S100, vascular and OSM / HBEGF responses refer to monocytes and macrophages. IBDverse donors each contribute to one inflammation group."
        + CI,
    )
    cq = [(c, "PF030") for c in sub] + [("MonoMac", f) for f in fid([11, 68, 75])]
    v = grad[grad.test == "Within CD"].set_index(["cell", "family"]).loc[cq]
    forest(
        a,
        v,
        ["Epithelium", "Goblet", "Enterocyte"] + namesof(fid([11, 68, 75])),
        [LINE["Epithelial"]] * 3 + [LINE["MonoMac"]] * 3,
        unit,
    )
    a = panel(
        p,
        "H",
        (91, 191, 92, 56),
        "Matched epithelial and myeloid cells",
        (30, 9, 18, 12),
        "matched.tsv",
        "HC3 regression on within-donor differences with BH correction across 27 interactions.",
        "For 37 inflamed and 40 uninflamed ileal samples, monocyte and macrophage scores were subtracted from epithelial scores within the same donor. Regressions adjusted for mapped depth and cell count in both lineages. A negative effect indicates a larger decrease in epithelium. Only RFLNB-associated epithelial identity passed correction."
        + CI,
    )
    f = fid([30, 68, 11, 4, 6, 19])
    v = get("matched.tsv").query("other=='Epithelial'").set_index("family").loc[f].copy()
    v["effect"] *= -1
    v["hi"], v["lo"] = -v["lo"], -v["hi"]
    forest(a, v, namesof(f), [BLUE] * 6, "Δ log2(CPM + 1)")
    p.save()
    results.append(
        [
            "S14",
            "炎症反应相近的结肠和皮肤出现相反的基质变化",
            "Perivascular matrix organization 在溃疡性结肠炎结肠和银屑病皮肤中的来源中位差异为 +1.01 和 −1.14 SD，跨部位反向检验 q = 0.0077。银屑病的三个治疗队列均出现回升，司库奇尤单抗组相对安慰剂增加 1.79 SD。Crohn 病回肠中，炎症组较非炎症组的 RFLNB-associated epithelial identity 在杯状和吸收性肠细胞中分别下降 0.26 和 0.66 个 log2(CPM + 1) 单位，整层上皮降幅大于同一供者的单核巨噬细胞。",
        ]
    )


if __name__ == "__main__":
    page1()
    page2()
    for f, r, k in [
        ("panels", rows, "figure panel data legend"),
        ("stats", stats, "panel test data detail"),
        ("results", results, "figure title summary"),
    ]:
        put(pd.DataFrame(r, columns=k.split()), f + ".tsv")
