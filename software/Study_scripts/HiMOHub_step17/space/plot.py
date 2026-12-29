from niche import *
from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, Normalize
from matplotlib import patches
import qa_pdf


def tab(n):
    return read(U / (n + ".tsv"))


def internal(n):
    return read(I / (n + ".tsv"))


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


p = Page("S35", 246)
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
        v = dict(np.load(I / (r.unit + ".npz")))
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
    x = tab("affectedMixing")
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


def heat(a, x, layout, rows, yticks, lim):
    data = []
    q = []
    for y in rows:
        g = x
        for k, v in zip(layout, y):
            g = g[g[k] == v]
        g = g.set_index("signal").loc[sig]
        data.append(g.effect)
        q.append(g.q)
    norm = TwoSlopeNorm(0, *lim) if lim[0] < 0 else Normalize(*lim)
    im = a.imshow(
        np.array(data),
        aspect="auto",
        interpolation="nearest",
        cmap=cmap if lim[0] < 0 else "OrRd",
        norm=norm,
    )
    a.set_xticks(range(4), ["C1Q+", "Early", "IFN", "S100"])
    a.set_yticks(range(len(rows)), yticks)
    a.tick_params(length=0, pad=2)
    for sp in a.spines.values():
        sp.set_visible(False)
    for i, j in zip(*np.where(np.asarray(q) < 0.05)):
        a.plot(j, i, "o", ms=2.8, color="black", mec="white", mew=0.3)
    return im


def forest(a, x, field, keys, lab, limits, xname, ticks):
    a.axvline(0, color="black", lw=0.65, ls=":")
    for j, (org, col) in enumerate(zip(Org, oc)):
        for k, key in enumerate(keys):
            u = x[(x.organ == org) & (x[field] == key)].iloc[0]
            cint(a, u, k + 0.14 * (j * 2 - 1), col)
    for h in range(1, len(keys)):
        a.axhline(h - 0.5, lw=0.45, color="#DCE4EC", zorder=-1)
    a.set_yticks(range(len(keys)), lab)
    a.set(xlim=limits, ylim=(len(keys) - 0.52, -0.51), xlabel=xname, xticks=ticks)


def scores():
    a = p.panel("D", (0, 59, 63, 65), "Cell program shifts", (22, 9, 3, 20))
    im = heat(
        a,
        tab("effects"),
        ["organ", "center"],
        [(o, c) for o in Org for c in names],
        ["Myeloid", "T", "Epi", "Fib"] * 2,
        (-0.12, 0.22),
    )
    a.axhline(3.5, color="black", lw=0.6)
    for j, org in enumerate(Org):
        a.text(
            -0.46,
            0.75 - 0.5 * j,
            org,
            rotation=90,
            va="center",
            ha="right",
            transform=a.transAxes,
            weight="bold",
        )
    text(3, 114.5, "Shift (SD)")
    cb(p.sub((25, 113, 32, 2.2)), im, [-0.1, 0, 0.2])
    a = p.panel("E", (63, 59, 59, 65), "Four-lineage coherence", (15, 11, 3, 14))
    forest(
        a,
        tab("coherence"),
        "signal",
        sig,
        ["C1Q+", "Early", "IFN", "S100"],
        (-0.055, 0.115),
        "Mean pairwise r",
        [-0.05, 0, 0.05, 0.1],
    )
    a.legend(
        handles(oc),
        Org,
        ncol=2,
        bbox_to_anchor=(0.5, 0.985),
        loc="lower center",
        handlelength=0.8,
        columnspacing=0.8,
    )
    a = p.panel("F", (122, 59, 61, 65), "C1Q+ correlations", (17, 11, 3, 14))
    pairs = [
        "Myeloid_Fibroblast",
        "Myeloid_T",
        "Myeloid_Epithelial",
        "T_Fibroblast",
        "T_Epithelial",
        "Epithelial_Fibroblast",
    ]
    forest(
        a,
        tab("pairs").query('signal=="Complement"'),
        "pair",
        pairs,
        ["M–Fib", "M–T", "M–Epi", "T–Fib", "T–Epi", "Epi–Fib"],
        (-0.1, 0.17),
        "Local correlation",
        [-0.1, 0, 0.1],
    )
    a.legend(
        handles(oc),
        Org,
        ncol=2,
        bbox_to_anchor=(0.5, 0.985),
        loc="lower center",
        handlelength=0.8,
        columnspacing=0.8,
    )


def lesion():
    a = p.panel("G", (0, 124, 54, 59), "Disease vs control", (13, 13, 3, 13))
    forest(
        a,
        tab("caseCoherence"),
        "signal",
        sig,
        ["C1Q+", "Early", "IFN", "S100"],
        (-0.145, 0.143),
        "Change in mean r",
        [-0.1, 0, 0.1],
    )
    a.legend(
        handles(oc),
        Org,
        ncol=2,
        bbox_to_anchor=(0.5, 0.985),
        loc="lower center",
        handlelength=0.8,
        columnspacing=0.8,
    )
    a = p.panel("H", (54, 124, 56, 59), "Myeloid and fibroblast", (22, 13, 2, 13))
    forest(
        a,
        tab("split"),
        "signal",
        ["C1Q_to_C1Q", "Matrix_to_matrix", "C1Q_to_matrix", "Matrix_to_C1Q"],
        ["C1Q / C1Q", "ECM / ECM", "C1Q / ECM", "ECM / C1Q"],
        (-0.06, 0.15),
        "Local correlation",
        [0, 0.05, 0.1],
    )
    a.legend(
        handles(oc),
        Org,
        ncol=2,
        bbox_to_anchor=(0.5, 0.985),
        loc="lower center",
        handlelength=0.8,
        columnspacing=0.8,
    )
    s = (
        internal("spot_geometry")
        .query('src=="Skin I" and group=="lesion"')
        .nlargest(1, "n_joint")
        .iloc[0]
    )
    o = dict(np.load(I / ("zone" + s.sec + ".npz")))
    xy = o["xy"]
    for j in range(2):
        a = p.panel(
            "IJ"[j], (110 + 36.5 * j, 124, 36.5, 59), ["Lichen planus", "S100"][j], (1, 7, 1, 16)
        )
        a.set_axis_off()
        a.set_aspect("equal")
        a.invert_yaxis()
        if j == 0:
            color = np.select([o["joint"], o["ref"]], [PURPLE, TEAL], default="#D6DFE5")
            a.scatter(*xy.T, c=color, s=6.3, marker="h", linewidth=0)
            a.legend(
                handles([PURPLE, TEAL]),
                ["Joint", "Reference"],
                loc="upper center",
                bbox_to_anchor=(0.5, -0.02),
                ncol=1,
                handlelength=0.8,
                labelspacing=0.25,
            )
        else:
            im = a.scatter(
                *xy.T,
                c=o["scores"][:, 6],
                cmap=cmap,
                s=6.3,
                marker="h",
                linewidth=0,
                vmin=-2,
                vmax=2,
            )
            text(162, 169.7, "SD")
            cb(p.sub((151, 172.5, 28, 2)), im, [-2, 0, 2])


def extension():
    a = p.panel("K", (0, 183, 65, 63), "Regional program shifts", (18, 9, 4, 21))
    im = heat(
        a,
        tab("regions"),
        ["src"],
        [(o,) for o in ["Gland", "Lung", "Skin I", "Skin II"]],
        ["Gland", "Lung", "Skin I", "Skin II"],
        (0, 0.8),
    )
    text(2, 236, "Shift (SD)")
    cb(p.sub((24, 235, 33, 2)), im, [0, 0.4, 0.8])
    a = p.panel("L", (65, 183, 60, 63), "Skin, paired sites", (14, 11, 3, 14))
    t = internal("paired")
    a.axhline(0, color="black", lw=0.65, ls=":")
    for k, key in enumerate(["Early", "S100"]):
        u = t[t.signal == key]
        for _, v in u.iterrows():
            x = np.array([0, 1]) + k * 2.3
            col = [TEAL, RED][int(v.src == "Skin II")]
            a.plot(x, [v.reference, v.lesion], "-o", lw=0.75, ms=2.8, color=col, alpha=0.71)
        a.plot(x, [u.reference.mean(), u.lesion.mean()], "-o", lw=1.4, ms=4, color="black")
        a.text(x.mean(), 1.49, key, ha="center", va="center", weight="bold")
    a.set(
        ylabel="Spatial shift (SD)", yticks=[-0.5, 0, 0.5, 1], xlim=(-0.5, 3.8), ylim=(-0.59, 1.67)
    )
    a.set_xticks([0, 1, 2.3, 3.3], ["NL", "L", "NL", "L"])
    a.legend(
        handles([TEAL, RED]),
        ["Skin I", "Skin II"],
        ncol=2,
        bbox_to_anchor=(0.5, 0.99),
        loc="lower center",
        handlelength=0.8,
        columnspacing=0.8,
    )
    a = p.panel("M", (125, 183, 58, 63), "Lesion minus nonlesion", (15, 10, 4, 14))
    a.axvline(0, lw=0.7, ls=":", color="black")
    data = tab("pairedSkin").set_index("signal")
    for i, key in enumerate(sig):
        u = data.loc[key]
        cint(a, u, i, RED)
        a.text(
            0.82,
            i,
            "%.3f" % u.q,
            ha="right",
            va="center",
            weight="bold" if u.q < 0.05 else "normal",
        )
    a.text(0.82, -0.85, "q", ha="right", va="center", weight="bold")
    a.set_yticks(range(4), ["C1Q+", "Early", "IFN", "S100"])
    a.set(xlim=(-0.15, 0.86), ylim=(3.6, -1.3), xticks=[0, 0.2, 0.4], xlabel="Paired change (SD)")


maps()
scores()
lesion()
extension()
p.save()
issues, docs, images = qa_pdf.audit("S35", p.dir.parent)
for nm, rows in [("issues", issues), ("docs", docs), ("images", images)]:
    pd.DataFrame(rows).to_csv(D / (nm + ".tsv"), index=False, sep="\t")
print("QA", len(issues), issues[:10])
