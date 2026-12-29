from analyses import *
from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle, Ellipse
from matplotlib.ticker import MaxNLocator, MultipleLocator
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch
from matplotlib import colors

plt.rcParams.update(
    {
        "legend.labelspacing": 0.14,
        "legend.columnspacing": 0.64,
        "legend.handlelength": 0.95,
        "legend.borderpad": 0.12,
        "legend.handletextpad": 0.23,
        "axes.labelpad": 1.15,
        "xtick.major.pad": 1.65,
        "ytick.major.pad": 1.65,
        "axes.labelsize": 9.5,
    }
)
rng = np.random.default_rng(9271)


def grab(k):
    return read(data / (k + ".tsv"))


def add(p, box, t, k, text, pad=(12, 8, 3, 11)):
    key = string.ascii_uppercase[len(p.rects)]
    if not hasattr(p, "legs"):
        p.legs = []
    f = next(
        fn
        for fn in (data / (k + ".tsv"), prev / "data" / (k + ".tsv"), src / (k + ".tsv"))
        if fn.is_file()
    )
    p.legs.append([p.name, p.name + key, os.path.relpath(f, here.parent), text])
    ax = p.panel(key, box, t, pad=pad)
    ax.xaxis.set_major_locator(MaxNLocator(3))
    ax.yaxis.set_major_locator(MaxNLocator(4))
    return ax


def writepages(p):
    p.save()
    df = pd.DataFrame(p.legs, columns="figure panel data legend".split())
    df.to_csv(here / (p.name + ".tsv"), index=False, sep="\t")
    pd.concat(
        [
            read(here / (k + ".tsv"))
            for k in ["F6", "F7", "S9", "S10"]
            if (here / (k + ".tsv")).exists()
        ]
    ).to_csv(here / "panels.tsv", index=False, sep="\t")


def divpal(c1=BLUE, c2=RED):
    return LinearSegmentedColormap.from_list("diver", [c1, "#FBFBFD", c2])


def hm(p, a, Z, xlab, ylab, lim, angle=0, quiet=False, cmap=None, gap=1.6):
    num = np.array(Z)
    lo, hi = lim
    m = a.imshow(
        num,
        aspect="auto",
        interpolation="nearest",
        vmin=lo,
        vmax=hi,
        cmap=divpal() if cmap is None else cmap,
    )
    a.set_xticks(
        range(num.shape[1]),
        xlab,
        rotation=angle,
        ha="right" if angle else "center",
        rotation_mode="anchor",
    )
    a.set_yticks(range(num.shape[0]), ylab)
    for sp0 in a.spines.values():
        sp0.set_visible(False)
    a.tick_params(axis="both", length=0, pad=2)
    if not quiet:
        for i in range(num.shape[0] - 1):
            a.axhline(i + 0.5, c="white", lw=0.72)
        for i in range(num.shape[1] - 1):
            a.axvline(i + 0.5, c="white", lw=0.72)
    bb = a.get_position()
    x = bb.x1 * p.w + gap
    y = (1 - bb.y1) * p.h
    h = bb.height * p.h
    p.fig.colorbar(
        m, cax=p.sub((x, y + 1.5, 1.8, h - 3)), ticks=[lo, 0, hi] if lo < 0 else [lo, hi]
    ).ax.tick_params(length=1.4, pad=1.5)


def logq(pval):
    return "q < 0.001" if pval < 0.001 else f"q = {pval:.3f}"


def panelrow(y, h, widths):
    assert sum(widths) == 183
    return [(sum(widths[:i]), y, w, h) for i, w in enumerate(widths)]


def violin(a, j, yy, col):
    yy = np.array(yy)
    obj = a.violinplot(yy, positions=[j], widths=0.78, showextrema=False)
    for bd in obj["bodies"]:
        bd.set_facecolor(col)
        bd.set_edgecolor(col)
        bd.set_alpha(0.27)
    a.scatter(
        j + rng.normal(0, 0.071, len(yy)),
        yy,
        c=col,
        edgecolors="white",
        linewidths=0.22,
        s=10,
        alpha=0.82,
    )
    a.hlines(np.median(yy), j - 0.2, j + 0.2, color="black", lw=1.35)


def ciarr(q):
    return q[["effect", "lo", "hi"]].to_numpy()


def lab(p, smaller=3):
    p.xaxis.set_major_locator(MaxNLocator(smaller))
    p.yaxis.set_major_locator(MaxNLocator(3))


def keys(v):
    return [names.get(i, i) for i in v]


def pear(a, X, Y, cc, xlabel, ylabel, angle=0, band=True):
    a.scatter(X, Y, c=cc, s=11, ec="white", lw=0.27, alpha=0.87, zorder=3)
    line(a, X, Y, ci=band)
    a.set(xlabel=xlabel, ylabel=ylabel)
    lab(a)
    # reserve an uncrowded edge for a rank coefficient
    left = ss.spearmanr(X, Y).statistic >= 0
    res = ss.spearmanr(X, Y)
    mark(
        a,
        "ρ " + f2(res.statistic).replace("−0.00", "0.00") + "  " + pnum(res.pvalue),
        (0.5, 0.975),
        align="center",
        zorder=9,
    )
    a.set_ylim(top=a.get_ylim()[1] + 0.14 * np.ptp(a.get_ylim()))


def qmark(ax, q, loc=(0.5, 0.97)):
    mark(ax, logq(q), loc, align="center")


def shade(ax, Z, palette):
    q = ax.imshow(Z, cmap=palette)
    return q


def box(ax, y, x, color, wh=0.49, j=0.15, s=8):
    y = np.asarray(y)
    ax.scatter(x + rng.uniform(-j, j, len(y)), y, color=color, s=s, alpha=0.65, lw=0)
    ax.boxplot(
        y,
        positions=[x],
        widths=wh,
        showfliers=False,
        manage_ticks=False,
        boxprops={"lw": 0.8, "color": "black"},
        medianprops={"lw": 1.5, "color": "black"},
        whiskerprops={"lw": 0.65, "color": "black"},
        capprops={"lw": 0.65, "color": "black"},
    )


def key(ax, labels, cols, loc="upper right", n=1, shape="o", **kw):
    h = [Line2D([0], [0], marker=shape, linestyle="none", color=c, markersize=5) for c in cols]
    ax.legend(h, labels, loc=loc, ncol=n, handlelength=0.72, **kw)


def vzero(ax):
    ax.axvline(0, lw=0.72, color="black", ls=(0, (2.5, 3)), zorder=0)


def hzero(ax):
    ax.axhline(0, lw=0.72, color="black", ls=(0, (2.5, 3)), zorder=0)


def mean_ci(x):
    x = np.array(x)
    m = x.mean()
    s = ss.t.ppf(0.975, len(x) - 1) * ss.sem(x)
    return m, m - s, m + s


def interval(ax, x, z, color, hor=True, mark="o", sz=4.6):
    e, l, h = z
    a, b = (e, x) if hor else (x, e)
    if hor:
        ax.hlines(x, l, h, colors=color, lw=1.23, zorder=3)
    else:
        ax.vlines(x, l, h, colors=color, lw=1.23, zorder=3)
    ax.plot(a, b, marker=mark, ms=sz, color=color, mec="white", mew=0.45, ls="none", zorder=4)


def pin(ax, labels, margin=0.56):
    ax.set_yticks(range(len(labels)), labels)
    ax.set_ylim(len(labels) - 1 + margin, -margin)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.spines["left"].set_visible(False)


def mark(ax, label, pos=(0.03, 0.97), align="left", va="top", **kw):
    return ax.text(*pos, label, ha=align, va=va, transform=ax.transAxes, size=9, **kw)


def f2(x):
    return f"{x:.2f}".replace("-", "−")


def flow(ax, names0, names1, a, cl):
    a = np.asarray(a)
    n = a.sum()
    space = 0.14 * n
    assert a.shape == (2, 2)
    low = 0.25
    hi = 0.75
    w = 0.035
    l0 = np.array([0, space + a[0].sum()], float)
    r0 = np.array([0, space + a[:, 0].sum()], float)
    for left, ds, sums, label in [(True, l0, a.sum(1), names0), (False, r0, a.sum(0), names1)]:
        for i, (z, s) in enumerate(zip(ds, sums)):
            x = low if left else hi
            ax.add_patch(
                Rectangle((x - w if left else x, z), w, s, facecolor=cl[i], edgecolor="none")
            )
            ax.text(
                x - w - 0.014 if left else x + w + 0.014,
                z + s / 2,
                label[i],
                ha="right" if left else "left",
                va="center",
            )
    for i in range(2):
        for j in range(2):
            z = a[i, j]
            y = l0[i]
            v = r0[j]
            x = low
            u = hi
            verts = [
                (x, y),
                (0.49, y),
                (0.51, v),
                (u, v),
                (u, v + z),
                (0.51, v + z),
                (0.49, y + z),
                (x, y + z),
                (x, y),
            ]
            p = MplPath(verts, [1, 4, 4, 4, 2, 4, 4, 4, 79])
            ax.add_patch(PathPatch(p, fc=cl[i], ec="none", alpha=0.45))
            frac = 0.28
            yy = (y + z / 2) + (v - y) * (0.115)
            ax.text(0.346, yy, str(int(z)), va="center", ha="center")
            l0[i] += z
            r0[j] += z
    ax.set(xlim=(0, 1), ylim=(space + n, 0))
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks([low, hi], ["Week 12", "Week 52"])
    ax.set_yticks([])
    ax.tick_params(length=0)


def line(ax, x, y, c="black", ci=True):
    x = np.asarray(x)
    y = np.asarray(y)
    a, b = np.polyfit(x, y, 1)
    v = np.linspace(x.min(), x.max(), 100)
    ax.plot(v, v * a + b, c=c, lw=1)
    if ci:
        u = ss.t.ppf(0.975, len(x) - 2) * np.sqrt(
            np.sum((a * x + b - y) ** 2)
            / (len(x) - 2)
            * (1 / len(x) + (v - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2))
        )
        ax.fill_between(v, v * a + b - u, v * a + b + u, color=c, lw=0, alpha=0.12)


def pnum(x, letter="P"):
    return letter + ("<0.001" if x < 0.001 else f"={x:.3f}")


def topnote(ax, s, m=0.20):
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + m * (hi - lo))
    mark(ax, s, (0.5, 0.98), align="center", bbox=dict(fc="white", ec="none", pad=0.25))


def dotq(ax, q):
    if q >= 0.05:
        pt = ax.lines[-1]
        pt.set_markeredgecolor(pt.get_color())
        pt.set_markerfacecolor("white")
        pt.set_markeredgewidth(0.85)
