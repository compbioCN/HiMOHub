"""Plate S67, coordinates in mm. Run after radial.py and contrast.py."""

from sources import *
from himofig import Page, BLUE, RED, TEAL, PURPLE, GOLD, PAL, plt, mpl
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import qa_pdf

page = Page("S67", 240)
d = read("niches")
r = read("radii")
z = pd.read_pickle(Q / "estimates.pkl")
term = (
    "organ=='Kidney' and partner=='C1Q Mac' and marker=='CD74' and model=='Field' and band=='Gap'"
)
rng = np.random.default_rng(739)


def qp(v):
    if v < 0.001:
        return "<0.001"
    return "%.3f" % v


def maps():
    sel = z.query(term + " and group=='Disease'").sort_values("beta")
    i = sel.iloc[len(sel) // 2].idx
    rec, f, xy, depth, reg, a, N, u, dist, m, t = pd.read_pickle(Q / f"graph{i}.pkl")
    use = f == pd.Series(f).value_counts().index[0]
    x0, y0 = np.median(xy[use], axis=0)
    x, y = xy[:, 1] - y0, xy[:, 0] - x0
    ok = np.zeros(len(x), bool)
    ok[a] = True
    pos = np.zeros(len(x), bool)
    pos[a] = m.CD74.values > 0
    # Centred on a 200-um tile with the most endothelial centers, independent of C1Q.
    rank = pd.DataFrame(
        dict(x=np.rint(x[ok & use] / 200), y=np.rint(y[ok & use] / 200))
    ).value_counts()
    cx, cy = np.array(rank.index[0]) * 200
    colors = [
        ("#DADFE2", np.ones(len(x), bool)),
        (TEAL, t.Fibroblasts.values),
        (PURPLE, t["T cells"].values),
        (PAL[15], ok & ~pos),
        (BLUE, pos),
        (RED, t["C1Q Mac"].values),
    ]
    A = page.panel(
        "A", (0, 0, 111, 57), "Lupus nephritis  |  Endothelial neighborhoods", (2, 7, 2, 15)
    )
    B = page.panel("B", (111, 0, 72, 57), "Perivascular detail", (1, 7, 2, 2))
    for ax, xx, yy, w, h, s, bar in [
        (A, (x[use].min() + x[use].max()) / 2, 0, 2735, 880, 0.82, 300),
        (B, cx, cy, 390, 263, 12, 50),
    ]:
        ax.set_xlim(xx - w / 2, xx + w / 2)
        ax.set_ylim(yy - h / 2, yy + h / 2)
        ax.set_aspect("equal")
        ax.axis("off")
        for n, (c, mask) in enumerate(colors):
            j = use & mask & (abs(x - xx) < w / 2) & (abs(y - yy) < h / 2)
            ax.scatter(
                x[j],
                y[j],
                s=s * (0.58 if n == 0 else 1 if n < 3 else 1.85),
                c=c,
                lw=0,
                rasterized=True,
            )
        bx = xx - 0.48 * w
        by = yy - 0.46 * h
        ax.plot([bx, bx + bar], [by, by], c="k", lw=1.8)
        ax.text(bx, by + 0.045 * h, f"{bar} µm", bbox=dict(color="white", alpha=0.9, pad=0.5))
    A.add_patch(Rectangle((cx - 195, cy - 131.5), 390, 263, ec="k", fc="none", lw=0.75))
    handles = [Line2D([0], [0], c=c, lw=0, marker="o", ms=5) for c, _ in colors[1:]]
    A.legend(
        handles,
        ["Fibroblasts", "T cells", "CD74− ECs", "CD74+ ECs", "C1Q+ myeloid"],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.09),
        handlelength=0.9,
        columnspacing=1,
        ncol=3,
    )


def heat():
    for i, k in enumerate(["Kidney", "Colon"]):
        A = page.panel(
            "CD"[i],
            (91.5 * i, 57, 91.5, 64),
            ("Kidney  |  Lupus nephritis", "Colon  |  Inflammatory bowel disease")[i],
            (24, 8, 4, 22),
        )
        h = d.query("group=='Disease' and model=='Field' and organ==@k and band=='Gap'").set_index(
            ["marker", "partner"]
        )
        rows = ["T cells", "Myeloid", "C1Q Mac", "B cells", "Plasma", "Fibroblasts"]
        cols = ["CD74", "ICAM1", "VCAM1", "Chemokine", "CCL2", "CXCL12"] + (
            ["SELE", "SELP"] if i == 0 else ["ACKR1", "HLA-DRA"]
        )
        arr = lambda t: h[t].unstack(0).loc[rows, cols].values
        cmap = mpl.colors.LinearSegmentedColormap.from_list(
            "EC", [BLUE, PAL[15], "white", PAL[11], RED]
        )
        im = A.imshow(arr("beta"), cmap=cmap, vmin=-1, vmax=1, aspect="auto")
        y, x = np.where(arr("q") < 0.05)
        A.scatter(x, y, s=7, c="black")
        A.set_yticks(
            range(6), ["T cells", "Myeloid", "C1Q+ myel.", "B cells", "Plasma", "Fibroblasts"]
        )
        A.set_xticks(
            range(8),
            [c.replace("Chemokine", "CXCL9/10") for c in cols],
            rotation=60,
            ha="right",
            rotation_mode="anchor",
        )
        A.tick_params(length=0)
        for v in A.spines.values():
            v.set_visible(False)
        cb = page.sub((91.5 * i + 4, 114, 26, 1.8))
        bar = page.fig.colorbar(im, cax=cb, orientation="horizontal", ticks=[-1, 0, 1])
        bar.outline.set_visible(False)
        cb.tick_params(length=0, pad=0.5)
        page.fig.text((91.5 * i + 17) / 183, 1 - 113 / 240, "Gap (pp)", ha="center")


def renal():
    A = page.panel("E", (0, 122, 58, 57), "C1Q+ myeloid cells", (14, 9, 3, 12))
    a = z.query(term)
    A.axhline(0, c="#B7BFCA", lw=0.75)
    for j, (group, c) in enumerate([("Reference", BLUE), ("Disease", RED)]):
        v = a[a.group == group].beta.values
        A.scatter(rng.uniform(-0.13, 0.13, size=len(v)) + j, v, s=12, c=c, lw=0)
        _, _, b, l, h, p = test(v)
        A.errorbar(j + 0.24, b, [[b - l], [h - b]], fmt="s", c="k", ms=3, capsize=2, lw=0.8)
    A.set(
        xticks=[0, 1],
        xticklabels=["Control\n6", "LN\n17"],
        yticks=[0, 0.3, 0.6, 0.9],
        ylabel="CD74 gap (pp)",
        ylim=(-0.18, 1.25),
        xlim=(-0.45, 1.6),
    )
    q = (
        read("renal")
        .query("marker=='CD74' and partner=='C1Q Mac' and model=='Field' and band=='Gap'")
        .iloc[0]
        .q
    )
    A.text(0.55, 1.11, "q = " + qp(q), ha="center")
    A.plot([0, 0, 1, 1], [0.99, 1.03, 1.03, 0.99], lw=0.8, c="black")
    B = page.panel("F", (58, 122, 62, 57), "Distance from endothelium", (15, 9, 4, 13))
    B.axhline(0, c="#B7BFCA", lw=0.75)
    for j, (group, c, n) in enumerate([("Disease", RED, "LN"), ("Reference", BLUE, "Control")]):
        v = (
            r.query("group==@group and marker=='CD74' and partner=='C1Q Mac'")
            .set_index("band")
            .loc[["0-20", "20-40", "40-60"]]
        )
        B.errorbar(
            np.arange(3) + 0.08 * (2 * j - 1),
            v.beta,
            [v.beta - v.lo, v.hi - v.beta],
            fmt="o-",
            c=c,
            ms=3,
            capsize=2,
            lw=1,
            label=n,
        )
    B.legend(loc="upper right", handlelength=0.9)
    B.set(
        xticks=range(3),
        xticklabels=["0–20", "20–40", "40–60"],
        ylabel="C1Q+ contrast (pp)",
        xlabel="Radius (µm)",
        yticks=[0, 0.2, 0.4, 0.6],
        ylim=(-0.21, 0.67),
        xlim=(-0.4, 2.39),
    )
    for j, x in enumerate(
        r.query("marker=='CD74' and partner=='C1Q Mac' and group=='Disease'")
        .set_index("band")
        .loc[["0-20", "20-40", "40-60"]]
        .itertuples()
    ):
        if x.q < 0.05:
            B.text(j - 0.08, x.hi + 0.025, "*", ha="center", weight="bold")
    C = page.panel("G", (120, 122, 63, 57), "Glomerular location", (15, 9, 3, 13))
    u = (
        read("compartment")
        .query("marker=='CD74' and partner=='C1Q Mac' and group=='Disease'")
        .set_index("stratum")
    )
    w = pd.read_pickle(Q / "compartment.pkl").query(
        "marker=='CD74' and partner=='C1Q Mac' and group=='Disease'"
    )
    C.axhline(0, c="#B7BFCA", lw=0.75)
    for j, (k, c) in enumerate([("Glomerular", BLUE), ("Periglomerular", RED), ("Other", TEAL)]):
        x = u.loc[k]
        C.errorbar(j, x.beta, [[x.beta - x.lo], [x.hi - x.beta]], fmt="o", c=c, ms=5, capsize=3)
        C.text(j, 1.14, qp(x.q), ha="center")
    C.text(-0.48, 1.14, "q", weight="bold", ha="center")
    C.set(
        ylabel="CD74 gap (pp)",
        yticks=[-0.2, 0.2, 0.6, 1.0],
        ylim=(-0.27, 1.28),
        xlim=(-0.65, 2.52),
        xticks=[0, 1, 2],
        xticklabels=["Glom.", "Peri.", "Other"],
    )


def forest(A, rows, lim, lab, colors):
    A.axvline(0, c="#99ABC3", lw=0.8)
    for i, (label, x) in enumerate(rows):
        A.errorbar(
            x.beta,
            i,
            xerr=[[x.beta - x.lo], [x.hi - x.beta]],
            fmt="o",
            c=colors[i],
            ms=4,
            capsize=1.8,
            lw=1.2,
        )
        A.text(1.03, i, qp(x.q), transform=A.get_yaxis_transform(), va="center")
    A.text(1.08, 1.02, "q", transform=A.transAxes, weight="bold")
    A.set(
        xlim=lim,
        yticks=range(len(rows)),
        yticklabels=[k for k, _ in rows],
        ylim=(len(rows) - 0.47, -0.52),
        xlabel=lab,
    )
    A.tick_params(axis="y", length=0)


def districts():
    A = page.panel("H", (0, 180, 96, 60), "Renal endothelial neighborhoods", (34, 10, 14, 12))
    v = d.query(
        "group=='Disease' and organ=='Kidney' and band=='Gap' and model=='Regional'"
    ).set_index(["marker", "partner"])
    pairs = [
        ("SELP", "T cells"),
        ("SELE", "T cells"),
        ("CD74", "T cells"),
        ("SELP", "Fibroblasts"),
        ("SELE", "Fibroblasts"),
        ("CD74", "Fibroblasts"),
    ]
    forest(
        A,
        [(k + "   " + b.lower().replace("t cells", "T cells"), v.loc[k, b]) for k, b in pairs],
        (-0.8, 1.8),
        "Adjusted gap (pp)",
        [PURPLE] * 3 + [TEAL] * 3,
    )
    B = page.panel("I", (96, 180, 87, 60), "Endothelial and C1Q RNA in tissue", (25, 10, 15, 12))
    g = (
        read("regions")
        .query("analysis=='Disease' and anchor=='Endothelium' and band=='Gap' and partner=='C1Q'")
        .set_index("src")
    )
    terms = ["Skin I", "Skin II", "Gland", "Brain", "Lung", "Synovium"]
    forest(
        B,
        [(k + "  " + str(g.loc[k].units), g.loc[k]) for k in terms],
        (-0.105, 0.165),
        "Spatial gap (Fisher z)",
        [BLUE] * 2 + [TEAL] * 4,
    )
    B.set_xticks([-0.1, 0, 0.1])


if __name__ == "__main__":
    maps()
    heat()
    renal()
    districts()
    page.save()
    issues, docs, images = qa_pdf.audit("S67", page.dir.parent)
    (Q / "layout.txt").write_text(str(docs) + "\n" + str(issues) + "\n" + str(images))
    print(issues[:20])
    assert not issues
