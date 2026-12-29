from himofig import *
from matplotlib.colors import LinearSegmentedColormap as cmap
from matplotlib.ticker import MaxNLocator
import qa_pdf

D = HERE / "phenotype"


def data(k):
    p = D / "public" / (k + ".tsv")
    if not p.exists():
        p = HERE / "expression" / "public" / p.name
    return pd.read_table(p)


A = "Immune matrix"
B = "Vascular stress"
C = "Epithelial vs stromal"
PC = [A, B, C]
cp = [PURPLE, TEAL, PAL[3]]
div = cmap.from_list("direction", [BLUE, "#a6d6e6", "#fffefa", "#faca9f", RED])
warm = cmap.from_list("injury", ["#cdedeb", TEAL, PURPLE, "#78245e"])


def annot(a, text, xy=(0.97, 0.94), ha="right"):
    a.text(*xy, text, ha=ha, va="top", transform=a.transAxes, fontsize=9)


def grid(p, key, box, title, d, cap, pad, ybar, ticks):
    a = p.panel(key, box, title, pad)
    im = a.imshow(d.values, aspect="auto", vmin=-cap, vmax=cap, interpolation="nearest", cmap=div)
    a.set_yticks(range(len(d)), d.index)
    a.set_xticks(range(len(d.columns)), d.columns)
    a.xaxis.tick_top()
    a.tick_params(length=0)
    a.spines[:].set_visible(False)
    cb = p.fig.colorbar(im, cax=p.sub(ybar), orientation="horizontal", ticks=ticks)
    cb.outline.set_linewidth(0.45)
    cb.ax.tick_params(length=1.4, pad=1)
    return a


def forest(a, d, labels, cs, xlab, ref=0, b="beta", stars=True, lims=None, ysz=0.57, exp=False):
    d = d.reset_index(drop=True)
    a.axvline(ref, color="k", lw=0.75, ls=":")
    for i, r in d.iterrows():
        v = np.array([r.lo, r[b], r.hi])
        if exp:
            v = np.exp(v)
        c = cs[i % len(cs)]
        a.plot(v[[0, 2]], [i, i], lw=1.4, color=c)
        a.scatter(
            v[1], i, s=25, color=c if r.get("q", 0) < 0.05 else "white", zorder=3, edgecolors=c
        )
        if stars and r.get("q", 1) < 0.05:
            sym = "***" if r.q < 0.001 else ("**" if r.q < 0.01 else "*")
            a.annotate(
                sym,
                (v[2], i),
                xytext=(1.7, -1.8),
                textcoords="offset points",
                va="center",
                fontsize=9,
            )
    a.set_yticks(range(len(d)), labels)
    a.tick_params(axis="y", length=0)
    a.set_ylim(len(d) - 1 + ysz, -ysz)
    a.set_xlabel(xlab)
    if lims:
        a.set_xlim(lims)
    else:
        l, h = a.get_xlim()
        a.set_xlim(l, h + (h - l) * (0.16 if stars else 0.02))
    a.xaxis.set_major_locator(MaxNLocator(4))
    a.spines["left"].set_visible(False)


def finish(p):
    p.save()
    print(qa_pdf.audit(p.name, HERE / "output")[0][:10])


def s46():
    p = Page("S46", 243)
    v = data("Loadings").dropna().set_index("short")[PC]
    rows = []
    for k in PC:
        rows += list(v.nlargest(3, k).index) + list(v.nsmallest(3, k).index)
    d = v.loc[list(dict.fromkeys(rows))]
    d.columns = ["Matrix", "Stress", "Epi."]
    grid(
        p,
        "A",
        (0, 0, 74, 90),
        "Program loadings",
        d,
        0.26,
        (34, 14, 3, 13),
        (35, 80, 34, 2.6),
        [-0.25, 0, 0.25],
    )
    u = data("Dimensions")
    a = p.panel("B", (74, 0, 55, 46), "Study-balanced PCA", (11, 9, 3, 12))
    a.bar(u["rank"], u.variance * 100, color=cp + ["#b8d3e3"] * 5)
    a.plot(u["rank"], u.null95 * 100, "o-", ms=2.7, color="black")
    a.set(xticks=range(1, 9), ylim=(0, 29), xlabel="Component", ylabel="Variance (%)")
    annot(a, "41.9%\nin first 3")
    g = data("Density_gain")
    a = p.panel("C", (129, 0, 54, 46), "Held-out cohorts", (8, 9, 3, 12))
    forest(a, g, ["2", "3", "4"], [BLUE], "Log density gain", b="gain", stars=False)
    a.set_ylabel("Groups")
    a.set_xticks([-0.08, 0, 0.08])
    c = data("Axis_correlations_pooled")
    d = (
        c[c.stage == "Learning"]
        .pivot(index="marker", columns="dimension", values="r")
        .loc[["M", "T", "F", "E", "Intensity", "Balance"], PC]
    )
    d.index = ["Myeloid", "T cell", "Fibroblast", "Epithelium", "Intensity", "Balance"]
    d.columns = ["Immune matrix", "Vascular stress", "Epi. vs stroma"]
    a = grid(
        p,
        "D",
        (74, 46, 109, 44),
        "Lineage RNA and inflammatory signals",
        d,
        0.8,
        (22, 13, 3, 10),
        (127, 81, 34, 2.3),
        [-0.8, 0, 0.8],
    )
    q = (
        c[c.stage == "Learning"]
        .pivot(index="marker", columns="dimension", values="q")
        .loc[["M", "T", "F", "E", "Intensity", "Balance"], PC]
    )
    y, x = np.where(q < 0.05)
    a.scatter(x, y, s=10, facecolor="k")
    a = p.panel("E", (0, 91, 67, 53), "IBDome, 226 participants", (12, 9, 13, 12))
    t = (
        pd.read_pickle(D / "private/gut_scores.pkl")
        .groupby("pid")[[A, B, "injury"]]
        .mean()
        .sort_values("injury")
    )
    im = a.scatter(
        t[A], t[B], s=13, c=t.injury, cmap=warm, edgecolor="white", linewidth=0.23, vmin=0, vmax=90
    )
    a.set(
        xlabel="Immune matrix (SD)",
        ylabel="Vascular stress (SD)",
        xticks=[-3, 0, 3],
        yticks=[-2, 0, 2, 4],
    )
    p.fig.colorbar(im, cax=p.sub((55.8, 104, 2.7, 27)), ticks=[0, 30, 60, 90])
    a = p.panel("F", (67, 91, 60, 53), "Histological injury", (19, 9, 3, 12))
    h = data("Histology")
    forest(
        a,
        h.query('scope=="All" and model=="Joint"'),
        ["Matrix", "Stress", "Epi.", "Intensity", "Balance"],
        cp + [BLUE, RED],
        "Injury (pp per SD)",
    )
    for j, col in enumerate([A, B]):
        a = p.panel("GH"[j], [(127, 91, 56, 53), (0, 144, 67, 49)][j], col, (18, 9, 3, 12))
        forest(
            a,
            h[(h.variable == col) & (h.model == "Joint")],
            ["All", "Paired", "CD", "UC", "Biopsy"],
            [cp[j]],
            "Injury (pp per SD)",
            lims=(-7, 23),
        )
        a.set_xticks([0, 10, 20])
    a = p.panel("I", (67, 144, 60, 49), "Response balance", (20, 9, 3, 12))
    v = data("Dispersion_summary").query(
        'scope=="All" and scale=="pooled" and axis=="Balance" and measure!="shift"'
    )
    forest(
        a,
        v,
        ["SD", "Gini", "Adj. SD", "Adj. Gini"],
        [BLUE, BLUE, RED, RED],
        "Case/control ratio",
        1,
        "estimate",
        lims=(0.8, 2.05),
    )
    a.set_xticks([1, 1.4, 1.8])
    u = data("Clinical_transfer").query('model=="Scores"')
    a = p.panel("J", (127, 144, 56, 49), "Disease activity", (17, 9, 3, 12))
    v = pd.concat(
        [
            u[(u.endpoint == e) & u.study.str.endswith(k)]
            for k, e in [("112366", "ses_cd"), ("92415", "mayo"), ("48452", "nas")]
        ]
    )
    forest(
        a, v, ["SES-CD", "", "Mayo", "", "NAS", ""], [BLUE, RED], "Activity (SD)", lims=(-0.46, 1.2)
    )
    a.set_xticks([0, 0.5, 1])
    a.set_yticks([0.5, 2.5, 4.5], ["SES-CD", "Mayo", "NAS"])
    for j, k in enumerate(["Intensity", "Balance"]):
        g = data("Clinical_transfer")
        d = pd.concat(
            [
                g[(g.variable == k) & (g.study == "GSE206285") & (g.model == m)].sort_values(
                    "endpoint"
                )
                for m in ["Scores", "Joint"]
            ]
        )
        a = p.panel(
            "KL"[j], (j * 91, 194, 91, 48), "Week 8 outcomes by " + k.lower(), (31, 9, 4, 12)
        )
        forest(
            a,
            d,
            ["Healing", "Remission", "Healing, joint", "Remission, joint"],
            [[BLUE, RED][j]],
            "Odds ratio per SD",
            1,
            exp=True,
            lims=(0.1, 1.46),
        )
        a.set_xticks([0.25, 0.5, 0.75, 1, 1.25])
    finish(p)


if __name__ == "__main__" and "46" in sys.argv:
    s46()


def s49():
    p = Page("S49", 246)
    fam1 = "Immunoglobulin"
    fam2 = "IL4I1 / IDO1"
    u = data("Histology_programs").query('model=="Intensity"')
    a = p.panel("A", (0, 0, 60, 56), "IBDome, 79 families", (13, 10, 4, 12))
    z = u.pivot(index="variable", columns="scope", values="beta")
    a.axhline(0, color="k", ls=":", lw=0.6)
    a.axvline(0, color="k", ls=":", lw=0.6)
    a.scatter(z.All, z["Same visit"], s=15, color="#90bfcd", edgecolors="white", lw=0.25)
    for k, col, offset in [(fam1, PURPLE, (-5, -15)), (fam2, RED, (-16, 2))]:
        x, y = z.loc[k]
        a.scatter(x, y, s=24, color=col)
        a.annotate(
            "Ig" if k == fam1 else k,
            (x, y),
            xytext=offset,
            textcoords="offset points",
            ha="right",
            arrowprops=dict(arrowstyle="-", lw=0.6),
        )
    a.set(
        ylim=(-21, 21),
        xlim=(-11, 12),
        xticks=[-10, 0, 10],
        xlabel="All visits (pp)",
        ylabel="Within visit (pp)",
    )
    a = p.panel("B", (60, 0, 61, 56), "Regional injury", (17, 10, 4, 12))
    h = pd.concat([u[u.variable == k] for k in [fam1, fam2]])
    forest(
        a,
        h,
        ["Ig, all", "Paired", "IDO, all", "Paired"],
        [PURPLE] * 2 + [RED] * 2,
        "Injury (pp per SD)",
        lims=(-1, 27),
    )
    a.set_xticks([0, 10, 20])
    a = p.panel("C", (121, 0, 62, 56), "Ig family partition", (19, 10, 4, 12))
    h = data("Family_dissection").query('model=="Partition" and scope in ["All","Same visit"]')
    ext = data("Context_isotype").query(
        'study=="GSE100833" and endpoint=="Baseline" and level=="Within" and model=="Common"'
    )
    forest(
        a,
        pd.concat([h, ext]),
        ["Ig, all", "Other", "Ig, pair", "Other", "Ig, CD", "Other"],
        [PURPLE, TEAL],
        "Difference (pp per SD)",
        lims=(-10, 30),
    )
    a.set_xticks([-10, 0, 10, 20, 30])
    a = p.panel("D", (0, 56, 99, 78), "Baseline biopsies, 38 donors", (17, 9, 4, 11))
    v = (
        data("Origin_lineage")
        .pivot(index="gene", columns="lineage", values="share")
        .loc[
            [
                "IL4I1",
                "CCL22",
                "IDO1",
                "LYZ",
                "VMO1",
                "MMP1",
                "IGHG1",
                "IGHG3",
                "S100A8",
                "S100A9",
                "LCN2",
                "DUOX2",
            ]
        ]
        * 100
    )
    idx = ["T", "DC", "MonoMac", "Fibroblast", "Epithelial", "Plasma"]
    v["Other"] = 100 - v[idx].sum(axis=1)
    yy = np.arange(len(v)) + 0.65 * (np.arange(len(v)) >= 6)
    l = 0
    for k, title in zip(
        idx + ["Other"],
        ["T cells", "DC", "Mono/Mac", "Fibroblasts", "Epithelium", "Plasma cells", "Other"],
    ):
        a.barh(yy, v[k], left=l, height=0.84, color=LINE.get(k, "#dbdfed"), label=title)
        l += v[k]
    a.set(
        xlim=(0, 158),
        ylim=(max(yy) + 0.6, -0.6),
        xticks=[0, 25, 50, 75, 100],
        yticks=yy,
        yticklabels=v.index,
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.spines["bottom"].set_bounds(0, 100)
    a.set_xlabel("RNA share (%)", x=0.32)
    a.legend(loc="center left", bbox_to_anchor=(0.63, 0.52), handlelength=0.85)
    a = p.panel("E", (99, 56, 84, 39), "Within-lineage RNA changes", (29, 9, 4, 12))
    h = data("Origin_paired_lineage")
    v = pd.concat(
        [
            h[(h.lineage == l) & (h.gene == g)]
            for l, g in [
                ("Plasma", "IGHG1"),
                ("Plasma", "IGHG3"),
                ("MonoMac", "S100A8"),
                ("MonoMac", "S100A9"),
                ("MonoMac", "IDO1"),
            ]
        ]
    )
    forest(
        a,
        v,
        ["Plasma, IGHG1", "Plasma, IGHG3", "M/M, S100A8", "M/M, S100A9", "M/M, IDO1"],
        [LINE["Plasma"]] * 2 + [LINE["MonoMac"]] * 3,
        "Change in log2 RNA",
    )
    a = p.panel("F", (99, 95, 84, 39), "Plasma cell composition", (23, 9, 5, 12))
    h = data("Origin_isotype")
    v = h[h.contrast.str.contains("fraction")]
    forest(
        a,
        v,
        ["IgG, gut", "IgA, gut", "IgG, colon", "IgA, colon"],
        [RED, BLUE],
        "Involved minus other (pp)",
        lims=(-39, 42),
    )
    a.set_xticks([-30, 0, 30])
    a = p.panel("G", (0, 135, 62, 55), "IgG to IgA RNA ratio", (18, 9, 3, 12))
    v = h[h.contrast.str.contains("log ratio")]
    forest(
        a,
        v,
        ["Plasma", "All cells", "Pl., colon", "All, colon"],
        [PURPLE, TEAL],
        "Change in log2 ratio",
        lims=(-0.16, 4.6),
    )
    a = p.panel("H", (62, 135, 62, 55), "Ratio and injury", (18, 9, 3, 12))
    v = data("Origin_isotype_histology")
    forest(
        a,
        v,
        ["All", "+ Total", "+ Infl.", "Paired", "+ Total", "+ Infl."],
        [PURPLE] * 3 + [TEAL] * 3,
        "pp per log2 ratio",
        lims=(-3.3, 9.1),
    )
    a.set_xticks([-3, 0, 3, 6, 9])
    a = p.panel("I", (124, 135, 59, 55), "IL4I1 / IDO1, UC", (22, 9, 3, 12))
    v = data("External_families")
    u = v[(v.study == "GSE206285") & (v.variable == fam2)]
    forest(
        a,
        u,
        ["Healing", "Adjusted", "Remission", "Adjusted"],
        [RED, BLUE],
        "Odds ratio",
        1,
        exp=True,
        lims=(0.25, 1.22),
    )
    a.set_xticks([0.4, 0.7, 1])
    v = data("Segment_followup").query('scope=="All"')
    for j, k in enumerate([fam2, B]):
        a = p.panel("JK"[j], (j * 61, 191, 61, 54), k, (16, 9, 3, 12))
        t = pd.concat([v[(v.variable == k) & (v.measure == m)] for m in ["Baseline", "Change"]])
        forest(
            a,
            t,
            ["W6", "W22", "Post", "Δ W6", "Δ W22", "Δ Post"],
            [BLUE] * 3 + [RED] * 3,
            "Involved (pp per SD)",
            lims=(-13, 49),
        )
        a.set_xticks([-10, 0, 20, 40])
    a = p.panel("L", (122, 191, 61, 54), "Vascular stress transfer", (19, 9, 4, 12))
    t = (
        data("Axis_transfer")
        .query('added=="Vascular stress" and metric=="AUROC"')
        .sort_values(["benchmark", "week"])
    )
    forest(
        a,
        t,
        ["W6", "W22", "W6, adj.", "W22, adj."],
        [TEAL, TEAL, PURPLE, PURPLE],
        "AUROC gain",
        b="gain",
        stars=False,
    )
    a.set_xticks([-0.03, 0, 0.05, 0.1], ["−.03", "0", ".05", ".10"])
    finish(p)


if __name__ == "__main__" and "49" in sys.argv:
    s49()
