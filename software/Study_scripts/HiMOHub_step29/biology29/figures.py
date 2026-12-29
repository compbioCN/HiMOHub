from base import *
from himofig import Page, BLUE, RED, TEAL, PURPLE, GOLD, PAL, mpl, plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from qa_pdf import audit


def sig(x):
    if x < 0.001:
        return "<0.001"
    return ("%.3f" % x).lstrip("0")


def finish(p):
    p.save()
    err, docs, _ = audit(p.name, W / "output")
    print(err[:18], docs[0])
    pd.DataFrame(docs, columns="file chars fonts min max rasters dpi margin".split()).to_csv(
        P / (p.name + "_audit.tsv"), sep="\t", index=False
    )


def plain(a):
    a.spines[:].set_visible(False)
    a.tick_params(length=0)


def forest(a, t, lbl, rng, xlab, cols, extra=0):
    a.axvline(0, c="black", lw=0.65, ls="--", zorder=0)
    a.set_xlim(*rng)
    a.set_ylim(len(t) - 0.4, -0.5 - extra)
    a.set_yticks(np.arange(len(t)), lbl)
    a.tick_params(axis="y", length=0)
    a.set_xlabel(xlab)
    a.spines["left"].set_visible(False)
    for i, (k, c) in enumerate(zip(t.itertuples(), cols)):
        a.plot([k.lo, k.hi], [i, i], color=c, lw=1.25, solid_capstyle="round")
        a.plot(k.estimate, i, "o", mfc=c, mec=c, ms=4)
        a.text(1.05, i, sig(k.q), ha="left", va="center", transform=a.get_yaxis_transform())
    a.text(1.05, 1.03, "q", ha="left", va="bottom", weight="bold", transform=a.transAxes)
    a.xaxis.set_major_locator(MaxNLocator(nbins=5))


def heat(p, key, left):
    # Clip only at the color scale. Input tables retain exact estimates.
    t = out("genesummary").query("program==@key")
    h = out("histogenes").query("program==@key")
    d = t[t.fold == "Discovery"].sort_values("estimate", ascending=False)
    g = list(d.gene)
    y = 15
    hh = 103
    box = (left, 0, 91, 134)
    a = p.panel("A" if key == "IFN" else "B", box, key + " program", (22, y, 34, 134 - y - hh))
    pal = LinearSegmentedColormap.from_list("expr", ["#f8fafa", "#91d2d3", BLUE, "#152451"])
    q = t.pivot(index="gene", columns="fold", values=["T", "MonoMac", "other"])
    v = q.loc[
        g, [(m, k) for k in ["Discovery", "Held out"] for m in ["T", "MonoMac", "other"]]
    ].to_numpy()
    im = a.pcolormesh(
        np.arange(7) - 0.5, np.arange(len(g) + 1) - 0.5, v, cmap=pal, vmin=0, vmax=12.5
    )
    a.invert_yaxis()
    a.set_yticks(np.arange(len(g)), g)
    a.set_xticks(range(6), ["T", "M", "P"] * 2)
    plain(a)
    a.xaxis.tick_top()
    a.axvline(2.5, c="white", lw=2.4)
    for j, l in enumerate(["Discovery", "Held out"]):
        a.text(0.25 + 0.5 * j, 1.047, l, ha="center", va="bottom", transform=a.transAxes)
    b = p.sub((left + 60, y, 30, hh))
    u = h.pivot(index="gene", columns="study", values="estimate").loc[g]
    cols = LinearSegmentedColormap.from_list("inj", [PURPLE, "white", RED])
    cm = b.pcolormesh(
        np.arange(3) - 0.5, np.arange(len(g) + 1) - 0.5, u, cmap=cols, vmin=-3, vmax=3
    )
    hit = h.pivot(index="gene", columns="study", values="q").loc[g] < 0.05
    i, j = np.where(hit.values)
    b.scatter(j, i, s=4, c="black")
    b.invert_yaxis()
    b.set_yticks([])
    b.set_xticks([0, 1], ["IBDome", "MSCCR"])
    b.xaxis.tick_top()
    plain(b)
    b.text(0.5, 1.047, "Injury slope", ha="center", va="bottom", transform=b.transAxes)
    for x, w, img, tt, tk in [
        (22, 35, im, "log2(CPM + 1)", [0, 4, 8, 12]),
        (60, 30, cm, "β (SD)", [-3, 0, 3]),
    ]:
        ax = p.sub((left + x, 120, w, 2))
        cb = p.fig.colorbar(img, cax=ax, orientation="horizontal", ticks=tk)
        cb.solids.set_rasterized(False)
        cb.outline.set_visible(False)
        cb.set_label(tt, fontsize=9)


def first():
    p = Page("S91", 246)
    heat(p, "IFN", 0)
    heat(p, "S100", 92)
    a = p.panel("C", (0, 134, 79, 55), "Monocyte/macrophage weight", (15, 9, 4, 12))
    s = out("shares").query("analysis=='Full'")
    for k, c, m in [("Discovery", BLUE, "o"), ("Held out", PAL[3], "^")]:
        u = s[s.fold == k]
        a.scatter(
            u.IFN_MonoMac,
            u.S100_MonoMac,
            s=17,
            marker=m,
            c=c,
            label=k,
            edgecolors="white",
            linewidth=0.25,
        )
    a.plot([0.25, 0.85], [0.25, 0.85], c="black", ls="--", lw=0.7)
    a.set(
        xlim=(0.25, 0.85),
        ylim=(0.25, 0.85),
        xticks=[0.3, 0.45, 0.6, 0.75],
        yticks=[0.3, 0.45, 0.6, 0.75],
        xlabel="IFN weight",
        ylabel="S100 weight",
    )
    a.legend(loc="lower right", handlelength=1.1, labelspacing=0.2)
    b = p.panel("D", (79, 134, 104, 55), "Paired difference in weight", (30, 10, 16, 12))
    r = out("triplet")
    q = r[r.contrast == "MonoMac_difference"].set_index(["analysis", "fold"])
    ixs = [
        (v, k) for v in ["Full", "Omit S100 genes", "Depth 5000"] for k in ["Discovery", "Held out"]
    ]
    t = q.loc[ixs]
    lab = ["Full · D", "Full · H", "Trimmed · D", "Trimmed · H", "5,000 · D", "5,000 · H"]
    forest(b, t, lab, (-0.01, 0.5), "S100 minus IFN", [BLUE, PAL[3]] * 3)
    b.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
    e = p.panel("E", (0, 189, 91, 57), "Cross-lineage coordination", (24, 10, 16, 12))
    q = r[r.analysis == "Coordination"].set_index(["contrast", "fold"])
    ixs = [
        (v, k)
        for v in ["IFN", "S100", "mixed", "IFN_minus_S100"]
        for k in ["Discovery", "Held out"]
    ]
    forest(
        e,
        q.loc[ixs],
        ["IFN · D", "IFN · H", "S100 · D", "S100 · H", "Mixed · D", "Mixed · H", "Δ · D", "Δ · H"],
        (-0.1, 0.47),
        "Mean r or difference",
        [BLUE, PAL[3]] * 4,
    )
    e.set_xticks([-0.1, 0, 0.1, 0.2, 0.3, 0.4])
    f = p.panel("F", (91, 189, 92, 57), "Epithelial and myeloid expression", (21, 15, 15, 12))
    v = out("epithelial")
    t = out("reversal").query("first=='Intestine' and second=='Airway or lung'").set_index("gene")
    gs = ["LAMP3", "KCNJ15", "STEAP4", "LGALS2"]
    ks = ["Intestine", "Airway or lung", "Skin"]
    f.axvline(0, c="black", lw=0.7, ls="--")
    for j, (k, c, l) in enumerate(zip(ks, [TEAL, BLUE, GOLD], ["Gut", "Airway/lung", "Skin"])):
        xs = []
        ys = []
        for i, g in enumerate(gs):
            u = v[(v.gene == g) & (v.group == k)]["diff"]
            xs.extend(u)
            ys.extend(np.repeat(i + 0.23 * (j - 1), len(u)))
        f.scatter(xs, ys, c=c, edgecolors="white", linewidth=0.3, s=16, label=l)
    for i, g in enumerate(gs):
        f.text(1.03, i, sig(t.loc[g, "q_delta"]), va="center", transform=f.get_yaxis_transform())
    f.text(1.03, 1.03, "q", weight="bold", transform=f.transAxes)
    f.legend(
        loc="lower center",
        bbox_to_anchor=(0.45, 1.01),
        handlelength=0.8,
        columnspacing=0.7,
        ncol=3,
        handletextpad=0.3,
    )
    f.set(
        yticks=np.arange(4),
        yticklabels=gs,
        ylim=(3.5, -0.5),
        xlim=(-9, 8),
        xlabel="Epithelial minus M (log2 scale)",
        xticks=[-8, -4, 0, 4, 8],
    )
    f.spines["left"].set_visible(False)
    f.tick_params(axis="y", length=0)
    finish(p)


if __name__ == "__main__":
    first()
