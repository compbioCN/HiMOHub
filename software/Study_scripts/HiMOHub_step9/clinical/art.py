from base import *
from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator, MultipleLocator
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch
from matplotlib import colors
import string

plt.rcParams["legend.labelspacing"] = 0.16
plt.rcParams["legend.columnspacing"] = 0.7
plt.rcParams["legend.handlelength"] = 1.12
plt.rcParams["legend.borderpad"] = 0.12
plt.rcParams["legend.handletextpad"] = 0.23
plt.rcParams["axes.labelpad"] = 1.6
LEGENDS = []
rng = np.random.default_rng(5026)


def add(p, box, t, src, data, text, pad=(14, 9, 4, 12)):
    key = string.ascii_uppercase[len(p.rects)]
    ext = (".tsv", ".tsv.gz")
    f = data if data.endswith(ext) else data + ".tsv"
    assert (out / f).is_file(), f
    LEGENDS.append([p.name + key, src, "derived/" + f, text])
    return p.panel(key, box, t, pad=pad)


def write():
    df = pd.DataFrame(LEGENDS, columns=["panel", "source", "data", "legend"])
    for key, g in df.groupby(df.panel.str[:-1]):
        g.to_csv(folder / (key + ".tsv"), sep="\t", index=False)
    pd.concat(
        [
            load(folder / (k + ".tsv"))
            for k in ["F6", "F7", "S7", "S9", "S10"]
            if (folder / (k + ".tsv")).exists()
        ],
        ignore_index=True,
    ).to_csv(folder / "panels.tsv", sep="\t", index=False)


def divpal(c1=BLUE, c2=RED):
    return LinearSegmentedColormap.from_list("diver", [c1, "#FCFCFC", c2])


def draw_hm(ax, values, xlabels, ylabels, clim, cmap=divpal(), fmt=".2f", zlabels=None):
    a = values.to_numpy() if isinstance(values, pd.DataFrame) else np.asarray(values)
    m = ax.imshow(a, vmin=clim[0], vmax=clim[1], aspect="auto", interpolation="nearest", cmap=cmap)
    ax.set_xticks(range(a.shape[1]), xlabels)
    ax.set_yticks(range(a.shape[0]), ylabels)
    ax.tick_params(axis="both", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for (i, j), v in np.ndenumerate(a):
        if not np.isfinite(v):
            continue
        label = (
            zlabels[i][j] if zlabels is not None else (fmt(v) if callable(fmt) else format(v, fmt))
        ).replace("-", "−")
        ax.text(j, i, label, ha="center", va="center", size=9)
    for i in range(a.shape[0] - 1):
        ax.axhline(i + 0.5, c="white", lw=1)
    for i in range(a.shape[1] - 1):
        ax.axvline(i + 0.5, c="white", lw=1)
    return m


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
