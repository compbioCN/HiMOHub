from lineage import *
from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

p = Page("S16", 234)
fig = p.fig
box = p.panel
shorts = ["MNP", "Fib", "EC", "Epi"]
linlabels = ["MNP", "Fibroblast", "Endothelial", "Epithelial"]
d = read("lineage_tests.tsv")


def heat(a, rows, labels, cb):
    y = (
        d[d.target.isin(rows)]
        .pivot(index="target", columns="lineage", values="r")
        .reindex(index=rows, columns=focus)
    )
    q = (
        d[d.target.isin(rows)]
        .pivot(index="target", columns="lineage", values="q")
        .reindex(index=rows, columns=focus)
    )
    im = a.imshow(
        y,
        cmap=LinearSegmentedColormap.from_list(
            "corr", [BLUE, "#A2CBE7", "#FFFFFF", "#F5C79E", RED]
        ),
        vmin=-0.8,
        vmax=0.8,
        aspect="auto",
    )
    a.set_facecolor("#EAEFF2")
    for sp in a.spines.values():
        sp.set_visible(False)
    a.set_xticks(range(len(focus)), shorts)
    a.set_yticks(range(len(rows)), labels)
    a.tick_params(length=0, pad=2)
    y1, x = np.where(q < 0.05)
    a.scatter(x, y1, s=9, c="black")
    bar = fig.colorbar(im, cax=p.sub(cb), ticks=[-0.8, 0, 0.8])
    bar.ax.set_title("r", size=9)
    bar.outline.set_visible(False)


a = box("A", (0, 0, 98, 90), "Partners of the immediate early response", (36, 9, 14, 7))
rr = [
    "PF068",
    "PF021",
    "PF080",
    "PF011",
    "PF085",
    "PF016",
    "PF079",
    "PF019",
    "PF070",
    "PF081",
    "PF007",
    "PF044",
    "PF009",
    "PF033",
    "PF003",
    "PF012",
]
heat(a, rr, cats.loc[rr, "short"].tolist(), [87, 24, 2.5, 38])
a = box("B", (98, 0, 85, 90), "Individual gene associations", (21, 9, 14, 7))
g = [
    "TNFAIP3",
    "ICAM1",
    "PLAUR",
    "JUNB",
    "ZFP36",
    "GADD45B",
    "THBS1",
    "HBEGF",
    "VEGFA",
    "ADORA2A",
    "CHI3L1",
    "TIMP3",
    "SPARC",
    "RARRES2",
    "MMP7",
    "FABP4",
]
heat(a, g, g, [172, 24, 2.5, 38])
for j, (x, w, k, title) in enumerate(
    [
        (0, 60, "PF068", "Vascular response"),
        (60, 62, "PF019", "Matrix turnover"),
        (122, 61, "FABP4", "FABP4"),
    ]
):
    a = box("CDE"[j], (x, 90, w, 59), title, (21, 9, 4, 12))
    f = d[d.target == k].set_index("lineage").loc[focus]
    a.set_ylim(3.65, -0.65)
    a.set_yticks(range(4), linlabels)
    a.tick_params(axis="y", length=0, pad=2)
    a.set_xlim(-0.6, 0.9)
    a.set_xticks([-0.5, 0, 0.5])
    a.set_xlabel("Partial correlation")
    a.spines["left"].set_visible(False)
    a.axvline(0, color="black", ls=":", lw=0.65)
    for i, t in enumerate(f.itertuples()):
        if i % 2 == 0:
            a.axhspan(i - 0.5, i + 0.5, color="#F1F5F8", zorder=-1)
        c = LINE.get(t.Index, [BLUE, TEAL, PURPLE, RED][i])
        a.plot([t.lo, t.hi], [i, i], color=c, linewidth=1.6)
        a.plot(t.r, i, "o", ms=5, mfc=c if t.q < 0.05 else "white", mec=c, markeredgewidth=1.2)
        a.text(-0.57, i - 0.27, "n = " + str(t.n), va="center", ha="left")
tx = read("lineage_delta_source.tsv")
ll = []
for letter, x0, k, lin, title in [
    ("F", 0, "PF019", "Endothelial", "Matrix turnover in matched donors"),
    ("G", 92, "FABP4", "MonoMac", "FABP4 in matched donors"),
]:
    sl = tx[(tx.lin == lin) & tx.other.eq("Epithelial") & tx.target.eq(k)].copy()
    sl["A"] = sl["B"] = np.nan
    for key, (a, b) in frameiter([lin, "Epithelial"]):
        yes = sl.project.eq(key["project"]) & sl.tissue.eq(key["tissue"])
        if not yes.any():
            continue
        u = unit(a, "Program" if k == "PF019" else "Gene")[k][0]
        v = unit(b, "Program" if k == "PF019" else "Gene")[k][0]
        assert np.isclose(sl.loc[yes, "delta"].item(), u - v)
        sl.loc[yes, ["A", "B"]] = u, v
    assert sl.A.notna().all()
    sl = sl.sort_values(["tissue", "n"], ascending=[True, False])
    ll.append(sl)
    a = box(letter, (x0, 149, 91, 85), title, (33, 19, 4, 12))
    c1 = LINE.get(lin, BLUE)
    c2 = LINE.get("Epithelial", RED)
    lb = sl.tissue.str.capitalize() + " (" + sl.n.astype(str) + ")"
    lb = lb.str.replace("Lung parenchyma", "Lung par.").str.replace("Endometrium", "Endom.")
    a.set_ylim(len(sl) - 0.4, -0.6)
    a.set_yticks(range(len(sl)), lb.tolist())
    a.tick_params(axis="y", length=0, pad=2)
    a.set_xlim(-1, 1)
    a.set_xticks([-0.8, -0.4, 0, 0.4, 0.8])
    a.set_xlabel("Partial correlation")
    a.spines["left"].set_visible(False)
    a.axvline(0, color="black", ls=":", lw=0.65)
    for i, t in enumerate(sl.itertuples()):
        if i % 2 == 0:
            a.axhspan(i - 0.5, i + 0.5, color="#F1F5F8", zorder=-1)
        a.plot([t.A, t.B], [i, i], color="#94AAB9", lw=1.3)
        a.plot(t.A, i, "o", ms=5, c=c1)
        a.plot(t.B, i, "o", ms=5, c=c2)
    a.legend(
        [Line2D([], [], linestyle="None", marker="o", markersize=5, color=c) for c in [c1, c2]],
        ["Endothelial" if lin == "Endothelial" else "MNP", "Epithelial"],
        bbox_to_anchor=(0.5, 1.125),
        loc="lower center",
        ncol=2,
        handlelength=0.7,
        columnspacing=0.8,
        borderaxespad=0,
        borderpad=0,
    )
    a.text(
        0.5,
        1.027,
        "Difference = 0.34, q = 0.0034" if k == "PF019" else "Difference = 0.42, q = 0.0027",
        ha="center",
        va="bottom",
        transform=a.transAxes,
    )
save(pd.concat(ll).rename(columns={"A": "reference_r", "B": "epithelial_r"}), "matched_lineages")
p.save()
