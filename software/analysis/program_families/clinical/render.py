from common import *

folder = base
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
    srcpath = (out / f) if (out / f).is_file() else (old / "derived" / f)
    assert srcpath.is_file(), srcpath
    LEGENDS.append([p.name + key, src, os.path.relpath(srcpath, base), text])
    return p.panel(key, box, t, pad=pad)


def write():
    df = pd.DataFrame(LEGENDS, columns=["panel", "source", "data", "legend"])
    for key, g in df.groupby(df.panel.str[:-1]):
        g.to_csv(folder / (key + ".tsv"), sep="\t", index=False)
    pd.concat(
        [
            pd.read_csv(folder / (k + ".tsv"), sep="\t")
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


from matplotlib.patches import Circle, Ellipse, Polygon, FancyBboxPatch
from scipy.interpolate import make_interp_spline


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


def scatter(ax, x, y, colors, xx, yy):
    ax.scatter(x, y, c=colors, s=10, ec="white", lw=0.2, alpha=0.84)
    line(ax, x, y)
    ax.set(xlabel=xx, ylabel=yy)
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.yaxis.set_major_locator(MaxNLocator(4))


def icon(ax, shape, x, y, r):
    if shape == "blood":
        ax.add_patch(
            FancyBboxPatch(
                (x - r * 0.36, y - r),
                r * 0.72,
                r * 2,
                boxstyle=f"round,pad=0,rounding_size={r * 0.35}",
                ec=BLUE,
                lw=1,
                fc="#ECF5FA",
            )
        )
        ax.add_patch(
            FancyBboxPatch(
                (x - r * 0.29, y - r * 0.93),
                r * 0.58,
                r * 1.35,
                boxstyle=f"round,pad=0,rounding_size={r * 0.29}",
                fc=RED,
                ec="none",
            )
        )
        ax.add_patch(
            Rectangle((x - 0.29 * r, y + 0.06 * r), 0.58 * r, 0.39 * r, fc=GOLD, ec="none")
        )
        ax.add_patch(
            Rectangle((x - 0.43 * r, y + 0.77 * r), 0.86 * r, 0.38 * r, fc=BLUE, ec="none")
        )
        ax.plot([x - 0.15 * r] * 2, [y - r * 0.53, y + r * 0.43], c="white", lw=1.2)
    if shape == "bowel":
        xx = np.array([-0.84, -0.8, -0.89, -0.56, -0.16, 0.26, 0.79, 0.89, 0.77, 0.53, 0.03, 0.02])
        yy = np.array([-0.45, 0.28, 0.67, 0.84, 0.73, 0.78, 0.67, 0.17, -0.36, -0.7, -0.88, -1.1])
        t = np.arange(len(xx))
        u = np.linspace(0, len(xx) - 1, 160)
        for w, c in [(2.2, "#824E5A"), (1.56, PAL[11])]:
            ax.plot(
                x + r * make_interp_spline(t, xx)(u),
                y + r * make_interp_spline(t, yy)(u),
                c=c,
                lw=w * r / 2.1,
                solid_capstyle="round",
            )
        a = np.linspace(-0.65, 0.32, 200)
        ax.plot(x + 0.50 * r * np.sin(a * 16), y + r * a, c=RED, lw=1.65)
    if shape == "skin":
        u = np.linspace(-1, 1, 180)
        for h, d, c in [
            (-0.85, 0.4, "#F8D795"),
            (-0.48, 0.64, "#F2B8A2"),
            (0.14, 0.3, RED),
            (0.42, 0.18, GOLD),
        ]:
            v = h + 0.045 * np.cos(u * 16)
            ax.fill_between(x + u * r, y + r * v, y + r * (v + d), color=c, lw=0)
        for i in [-0.7, -0.33, -0.05, 0.25, 0.75]:
            ax.add_patch(Ellipse((x + i * r, y - 0.13 * r), 0.14 * r, 0.11 * r, fc=PURPLE))
        ax.plot([x + 0.03 * r, x - 0.09 * r], [y - 0.10 * r, y + 0.99 * r], lw=0.95, c="#603814")
    if shape == "slide":
        ax.add_patch(Rectangle((x - r, y - 0.63 * r), 2 * r, 1.26 * r, ec=BLUE, lw=1, fc="#E3F0F5"))
        ax.add_patch(Rectangle((x - r, y - 0.63 * r), 0.44 * r, 1.26 * r, ec="none", fc=PAL[15]))
        for i in range(4):
            ax.add_patch(
                Ellipse(
                    (x + (0.12 + i % 2 * 0.6 - 0.23) * r, y + (-0.27 + i // 2 * 0.52) * r),
                    0.63 * r,
                    0.32 * r,
                    angle=30,
                    fc=PAL[1],
                    ec=PURPLE,
                    lw=0.6,
                )
            )


def bare(ax, w, h):
    ax.axis("off")
    ax.set(xlim=(0, w), ylim=(0, h))


def arr(ax, x, y, u, v):
    ax.annotate(
        "",
        xy=(u, v),
        xytext=(x, y),
        arrowprops=dict(arrowstyle="->", lw=0.85, shrinkA=0, shrinkB=0, color="black"),
    )


def matrix(ax, z, xlab, ylab, lim=0.85, fmt=".2f"):
    draw_hm(ax, z, xlab, ylab, [-lim, lim], divpal("#74AED2", "#F58F72"), fmt=fmt)


def coef(ax, g, a, b, est, lo, hi, lab, cols, offset=0.14):
    vzero(ax)
    pin(ax, [p for p, v in lab])
    for i, (n, k) in enumerate(lab):
        for j, u in enumerate(a):
            h = g[(g[b] == u) & (g.feature == k)].iloc[0]
            interval(ax, i + (j - 0.5) * 2 * offset, h[[est, lo, hi]], cols[j])


def dots(ax, g, keys, labels, colors, shift=0):
    for i, k in enumerate(keys):
        u = g[k].values
        ax.scatter(
            i + shift + rng.uniform(-0.10, 0.10, len(u)),
            u,
            s=7.5,
            color=colors[i],
            ec="white",
            alpha=0.72,
            lw=0.12,
        )
        interval(ax, i + shift, mean_ci(u), "black", False)
    ax.set_xticks(range(len(keys)), labels)
