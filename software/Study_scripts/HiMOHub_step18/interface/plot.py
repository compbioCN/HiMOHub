from regions18 import *
from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, Normalize
from matplotlib import patches
import qa_pdf


def tab(n):
    return read(U / (n + ".tsv"))


def internal(n):
    return read(S35 / "local" / (n + ".tsv"))


def stars(v):
    return "***" if v < 0.001 else "**" if v < 0.01 else "*" if v < 0.05 else ""


def handles(cols):
    return [Line2D([], [], marker="o", color=c, lw=0, ms=6) for c in cols]


def cint(a, x, y, co):
    a.hlines(y, x.low, x.high, lw=1.05, color=co)
    a.plot(x.effect, y, "o", ms=4.7, mfc=co if x.q < 0.05 else "white", mec=co)


def cb(cax, img, ticks, fmt=None):
    c = p.fig.colorbar(img, cax=cax, orientation="horizontal", ticks=ticks, format=fmt)
    c.ax.tick_params(length=1.5, pad=1)
    c.outline.set_linewidth(0.5)


def text(x, y, label, **kw):
    p.fig.text(x / p.w, 1 - y / p.h, label, ha="left", va="center", size=9, **kw)


p = Page("F5", 246)
cols = [LINE["MonoMac"], LINE["T"], LINE["Epithelial"], LINE["Fibroblast"]]
Org = ["Colon", "Kidney"]
oc = [BLUE, PURPLE]
sig = ["Complement", "Early", "IFN", "S100"]
ss = ["C1Q–ECM", "Early", "IFN", "S100"]
cmap = LinearSegmentedColormap.from_list("div", [BLUE, "#E1EFF6", "#FFFFFF", "#FCE5D2", RED])


def maps():
    meta = internal("mapdata")
    for j, org in enumerate(Org):
        r = meta[meta.organ == org].nlargest(1, "joint").iloc[0]
        v = dict(np.load(S35 / "local" / (r.unit + ".npz")))
        ix = v["field"] == r.field
        xy = v["xy"][ix]
        c = v["c"][ix]
        joint = (v["joint"][ix]) & (c == 2)
        a = p.panel(
            "AB"[j],
            (j * 58, 0, 58, 59),
            ["Colon, Crohn disease", "Kidney, lupus nephritis"][j],
            (1, 7, 1, 10),
        )
        mu = np.median(cKDTree(xy).query(xy, k=25)[0][:, -1])
        w = 18 * mu
        h = 13.4 * mu
        cnt = np.median(xy[joint], axis=0)
        # Choose a dense window by the number of complete epithelial neighborhoods alone.
        grid = np.c_[
            np.meshgrid(
                np.linspace(xy[:, 0].min(), xy[:, 0].max(), 35),
                np.linspace(xy[:, 1].min(), xy[:, 1].max(), 45),
            )[0].ravel(),
            np.meshgrid(
                np.linspace(xy[:, 0].min(), xy[:, 0].max(), 35),
                np.linspace(xy[:, 1].min(), xy[:, 1].max(), 45),
            )[1].ravel(),
        ]
        cnt = grid[
            np.argmax(
                cKDTree(xy[joint] / [w, h]).query_ball_point(
                    grid / [w, h], 0.5, p=np.inf, return_length=True
                )
            )
        ]
        xy = (xy - cnt) / mu
        visible = (abs(xy[:, 0]) < 9) & (abs(xy[:, 1]) < 6.7)
        for k in [-1, 2, 3, 0, 1]:
            sub = (c == k) & visible
            a.scatter(
                *xy[sub].T,
                s=6 if k == -1 else 11,
                fc="#E1E6EA" if k == -1 else cols[k],
                ec="white",
                lw=0.22,
            )
        z = joint & visible
        a.scatter(*xy[z].T, facecolors="none", edgecolors="#202A34", s=13, lw=0.42)
        a.plot([-8.5, -5.5], [5.9, 5.9], lw=3.7, color="white", solid_capstyle="butt")
        a.plot([-8.5, -5.5], [5.9, 5.9], lw=2, color="black", solid_capstyle="butt")
        a.set(xlim=(-9, 9), ylim=(6.7, -6.7))
        a.set_aspect("equal")
        a.set_axis_off()
        ids = [0, 1] if not j else [2, 3]
        a.legend(
            handles([cols[k] for k in ids]),
            [["Myeloid", "T cell"], ["Epithelium", "Fibroblast"]][j],
            loc="upper center",
            bbox_to_anchor=(0.5, -0.005),
            ncol=2,
            columnspacing=0.8,
            handlelength=0.9,
        )
    # C
    a = p.panel("C", (116, 0, 67, 59), "T and myeloid co-occurrence", (15, 10, 3, 14))
    x = tab("priorAffectedMixing")
    y = internal("geometry").query('zone=="Interface" and dx not in ["HC","Ctrl"]')
    a.axvline(0, lw=0.75, color="black", ls=":")
    for i, (org, center) in enumerate([(o, c) for o in Org for c in names[2:]]):
        u = x[(x.organ == org) & (x.center == center)].iloc[0]
        v = y[(y.organ == org) & (y.center == center)].log2oe
        a.scatter(
            v,
            i + np.linspace(-0.18, 0.18, len(v)),
            s=10,
            facecolor=oc[i // 2],
            alpha=0.32,
            linewidth=0,
        )
        cint(a, u, i, oc[i // 2])
        a.text(
            0.57,
            i,
            "<0.001" if u.q < 0.001 else "%.3f" % u.q,
            ha="right",
            va="center",
            weight="bold",
        )
    a.text(0.57, -0.78, "q", ha="right", va="center", weight="bold")
    a.set_yticks(range(4), ["Epi", "Fib", "Epi", "Fib"])
    a.set(
        xlim=(-0.08, 0.60),
        ylim=(3.6, -1.2),
        xticks=[0, 0.2, 0.4],
        xlabel="log2(observed / expected)",
    )
    a.axhline(1.5, lw=0.6, color="#C2D5DF")
    a.legend(
        handles(oc),
        Org,
        ncol=2,
        bbox_to_anchor=(0.5, 0.97),
        loc="lower center",
        handlelength=0.8,
        columnspacing=0.8,
    )


def show_heat(a, g, rows, labs, columns, colnames, limits):
    d = g.pivot(index="signal", columns="label", values="effect").reindex(
        index=rows, columns=columns
    )
    q = g.pivot(index="signal", columns="label", values="q").reindex(index=rows, columns=columns)
    im = a.imshow(
        d.values,
        aspect="auto",
        interpolation="nearest",
        cmap=cmap if limits[0] < 0 else "OrRd",
        vmin=limits[0],
        vmax=limits[1],
    )
    for i, j in zip(*np.where(q.values < 0.05)):
        a.plot(j, i, "o", ms=3.2, color="black", mec="white", mew=0.35)
    for i, j in zip(*np.where(d.isna())):
        a.plot(j, i, "x", ms=4, color="black", mew=1)
    a.set_xticks(range(len(columns)), colnames)
    a.set_yticks(range(len(rows)), labs)
    a.tick_params(length=0, pad=2)
    for sp in a.spines.values():
        sp.set_visible(False)
    return im


def forest_tick(a, t, names, limits, lab, ticks):
    a.axvline(0, color="black", lw=0.65, ls=":")
    for j, y in enumerate(t.itertuples()):
        cint(a, y, j, TEAL if y.q < 0.05 else BLUE)
    for j in range(1, len(t)):
        a.axhline(j - 0.5, color="#DCE4EC", lw=0.45, zorder=-1)
    a.set_yticks(range(len(t)), names)
    a.set(ylim=(len(t) - 0.5, -0.5), xlim=limits, xlabel=lab, xticks=ticks)


def segmented():
    a = p.panel("D", (0, 59, 71, 62), "T cells at fixed myeloid count", (20, 12, 3, 16))
    z = tab("cells").query('model=="AddT"').copy()
    z["label"] = z.organ + z.center
    columns = [o + c for o in Org for c in ["Myeloid", "Epithelial", "Fibroblast"]]
    im = show_heat(
        a,
        z,
        ["CXCL9", "CXCL10", "CXCL8", "Local3", "Early", "S100", "Complement"],
        ["CXCL9", "CXCL10", "CXCL8", "3 genes", "Early", "S100", "C–M"],
        columns,
        ["M", "Epi", "Fib"] * 2,
        (-0.1, 0.1),
    )
    a.axvline(2.5, lw=0.75, color="black")
    for j, org in enumerate(Org):
        a.text(
            0.25 + 0.5 * j,
            1.04,
            org,
            ha="center",
            va="bottom",
            transform=a.transAxes,
            weight="bold",
        )
    text(4, 112.4, "Shift (SD)")
    cb(p.sub((27, 111.5, 36, 1.9)), im, [-0.1, 0, 0.1])
    a = p.panel("E", (71, 59, 59, 62), "Myeloid CXCL10", (15, 11, 3, 14))
    d = read(I / "segmented.tsv").query('signal=="CXCL10" and center=="Myeloid" and model=="AddT"')
    a.axhline(0, color="black", lw=0.7, ls=":")
    for j, org in enumerate(Org):
        t = z[(z.organ == org) & (z.center == "Myeloid") & (z.signal == "CXCL10")].iloc[0]
        u = d[d.organ == org]
        a.scatter(j + np.linspace(-0.15, 0.15, len(u)), u.delta, color=oc[j], s=12, lw=0, alpha=0.5)
        a.plot([j - 0.23, j + 0.23], [t.effect, t.effect], color=oc[j], lw=2)
        a.plot([j, j], [t.lo, t.hi], color=oc[j], lw=1.35)
        a.text(j, 0.192, "q < 0.001" if t.q < 0.001 else f"q = {t.q:.2f}", ha="center", va="center")
    a.set_xticks([0, 1], Org)
    a.set(
        xlim=(-0.51, 1.51),
        ylim=(-0.148, 0.217),
        ylabel="Matched shift (SD)",
        yticks=[-0.1, 0, 0.1, 0.2],
    )
    a = p.panel("F", (130, 59, 53, 62), "Colon, myeloid–T pairs", (17, 11, 3, 14))
    v = read(V / "ColonTests.tsv").query("mode=='Local'")
    save(v, "colonPairs", U)
    x = (
        v[v.pair.eq("MNP–T")]
        .set_index("program")
        .loc[["Early", "Complement", "IFN", "Stress", "S100"]]
        .rename(columns={"mean": "effect", "lo": "low", "hi": "high"})
    )
    forest_tick(
        a,
        x,
        ["Early", "C–M", "IFN", "Stress", "S100"],
        (-0.04, 0.081),
        "Neighbor r",
        [0, 0.04, 0.08],
    )


def regions():
    u = (
        internal("spot_geometry")
        .query('src=="Skin I" and group=="lesion"')
        .nlargest(1, "n_joint")
        .iloc[0]
    )
    h = dict(np.load(I / ("zone" + u.sec + ".npz")))
    xy = h["xy"]
    for j in range(3):
        a = p.panel(
            "GHI"[j],
            (j * 39, 121, 39, 56),
            ["Lichen planus", "Four genes", "Early response"][j],
            (1, 7, 1, 11),
        )
        a.set_axis_off()
        a.set_aspect("equal")
        a.invert_yaxis()
        if j == 0:
            col = np.select([h["joint"], h["ref"]], [PURPLE, TEAL], default="#D6DFE5")
            a.scatter(*xy.T, c=col, s=7, marker="h", lw=0)
            a.legend(
                handles([PURPLE, TEAL]),
                ["Joint", "Reference"],
                loc="upper center",
                bbox_to_anchor=(0.5, -0.01),
                ncol=1,
                handlelength=0.8,
                labelspacing=0.15,
            )
        else:
            im = a.scatter(
                *xy.T,
                c=h["scores"][:, list(G).index(["", "Local4", "Early"][j])],
                cmap=cmap,
                s=7,
                marker="h",
                linewidth=0,
                vmin=-2,
                vmax=2,
            )
            cb(p.sub((j * 39 + 6, 167.7, 27, 2)), im, [-2, 0, 2])
    a = p.panel("J", (117, 121, 66, 56), "Spatial enrichment", (20, 7, 4, 16))
    d = tab("shifts").rename(columns={"src": "label"})
    im = show_heat(
        a,
        d,
        ["CXCL9", "CXCL10", "CXCL8", "S100A12", "Local4", "Early", "S100", "Complement"],
        ["CXCL9", "CXCL10", "CXCL8", "S100A12", "4 genes", "Early", "S100", "C–M"],
        ["Gland", "Lung", "Skin I", "Skin II"],
        ["Gland", "Lung", "Skin I", "Skin II"],
        (0, 0.8),
    )
    text(120, 168.8, "Shift (SD)")
    cb(p.sub((143, 167.7, 32, 2)), im, [0, 0.4, 0.8])


def final():
    a = p.panel("K", (0, 177, 68, 69), "Adjusted spatial correlations", (16, 12, 3, 14))
    x = tab("associations").query('anchor=="Local4" and model=="Adjusted"')
    y = tab("averageR").query('anchor=="Local4"').assign(src="All")
    x = pd.concat([x, y]).rename(columns={"lo": "low", "hi": "high"})
    colors = [RED, BLUE, TEAL]
    labs = ["Early", "S100*", "C–M"]
    for i, src in enumerate(["Gland", "Lung", "Skin I", "Skin II", "All"]):
        for j, key in enumerate(["Early", "S100trim", "Complement"]):
            u = x[(x.target == key) & (x.src == src)].iloc[0]
            cint(a, u, i + 0.235 * (j - 1), colors[j])
        if i < 4:
            a.axhline(i + 0.5, color="#D6DFE5", lw=0.55)
    a.axvline(0, color="black", lw=0.65, ls=":", zorder=-1)
    a.set_yticks(range(5), ["Gland", "Lung", "Skin I", "Skin II", "All"])
    a.set(
        ylim=(4.5, -0.6),
        xlabel="Partial correlation",
        xlim=(-0.26, 0.57),
        xticks=[-0.2, 0, 0.2, 0.4],
    )
    a.legend(
        handles(colors),
        labs,
        ncol=3,
        bbox_to_anchor=(0.48, 0.995),
        loc="lower center",
        handlelength=0.75,
        columnspacing=0.65,
    )
    a = p.panel("L", (68, 177, 54, 69), "Paired skin regions", (14, 12, 3, 14))
    t = read(I / "paired.tsv").query('signal=="Local4"')
    a.axhline(0, color="black", lw=0.6, ls=":")
    for _, u in t.iterrows():
        a.plot(
            [0, 1],
            [u.reference, u.lesion],
            "-o",
            color=[TEAL, RED][int(u.src == "Skin II")],
            alpha=0.72,
            lw=1,
            ms=4,
        )
    a.plot([0, 1], [t.reference.mean(), t.lesion.mean()], "-o", color="black", lw=1.65, ms=5)
    a.set_xticks([0, 1], ["NL", "L"])
    a.set(
        ylabel="Four-gene shift (SD)",
        ylim=(-0.54, 1.36),
        xlim=(-0.25, 1.25),
        yticks=[-0.5, 0, 0.5, 1],
    )
    a.legend(
        handles([TEAL, RED]),
        ["Skin I", "Skin II"],
        ncol=2,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.99),
        handlelength=0.75,
        columnspacing=0.55,
    )
    a = p.panel("M", (122, 177, 61, 69), "Lesion minus nonlesion", (19, 12, 3, 14))
    t = (
        tab("lesion")
        .set_index("signal")
        .loc[["Local4", "Early", "S100", "Complement"]]
        .rename(columns={"lo": "low", "hi": "high"})
    )
    forest_tick(
        a,
        t,
        ["4 genes", "Early", "S100", "C–M"],
        (-0.1, 1.13),
        "Paired change (SD)",
        [0, 0.2, 0.4, 0.6],
    )
    a.text(1.1, -0.7, "q", ha="right", va="center", weight="bold")
    for i, u in enumerate(t.itertuples()):
        a.text(
            1.1, i, f"{u.q:.3f}", weight="bold" if u.q < 0.05 else "normal", ha="right", va="center"
        )
    a.set_ylim(3.5, -1.1)


maps()
segmented()
regions()
final()
p.save()
issues, docs, images = qa_pdf.audit("F5", p.dir.parent)
for nm, rows in [("issues", issues), ("docs", docs), ("images", images)]:
    pd.DataFrame(rows).to_csv(D / (nm + ".tsv"), index=False, sep="\t")
print("QA", len(issues), issues[:10])
