from himofig import *
from core23.art import heat, forest, done
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import LinearSegmentedColormap

D = HERE / "core24"
O = D / "public"
Q = D / "private"


def read(k, pre="Course24"):
    path = {
        "Course24": D,
        "Recovery24": D,
        "State24": HERE / "states24",
        "Clinical24": HERE / "clinical24",
        "Cell23": HERE / "cells23",
        "Follow23": HERE / "follow23",
        "Recall23": HERE / "core23",
        "Matrix23": HERE / "core23",
    }[pre]
    return pd.read_table(path / "public" / (pre + "_" + k + ".tsv"))


def qtxt(v):
    return "q < 0.001" if v < 0.001 else "q = %.3f" % v


def slope(a, y, labels, colors, yl, title="", yt=None):
    for j, row in enumerate(y):
        a.plot([0, 1], row, "o-", lw=0.73, ms=2.9, color=colors[j % len(colors)], alpha=0.55)
    a.plot([0, 1], np.mean(y, axis=0), "D-", lw=1.75, ms=4, color="black")
    a.set_xticks([0, 1], labels)
    a.set_xlim(-0.35, 1.35)
    a.set_ylabel(yl)
    a.yaxis.set_major_locator(MaxNLocator(4))
    if yt:
        a.set_ylim(*yt)
    else:
        l, h = a.get_ylim()
        a.set_ylim(l - 0.05 * (h - l), h + 0.35 * (h - l))
    if title:
        a.text(0.5, 0.975, title, va="top", ha="center", transform=a.transAxes)


def strip(a, d, labels, colors, yl):
    a.axhline(0, color="k", lw=0.7, ls=":")
    for i, x in enumerate(d):
        y = np.asarray(x)
        j = np.random.default_rng(2408 + i).uniform(-0.18, 0.18, len(y))
        a.scatter(i + j, y, c=colors[i], s=10, alpha=0.65, linewidths=0)
        a.plot(i, y.mean(), "D", ms=4, c="black")
    a.set_xticks(range(len(d)), labels)
    a.set_xlim(-0.56, len(d) - 0.44)
    a.set_ylabel(yl)


def dots(a, series, cols, rows, labels, levels, scale, rot=45):
    m = series.pivot(index="row", columns="col", values="beta").reindex(index=rows, columns=cols)
    q = series.pivot(index="row", columns="col", values="q").reindex_like(m)
    cmap = LinearSegmentedColormap.from_list("br", [BLUE, "#8AB6D6", "#FFFFFF", "#F5BA98", RED])
    cmap.set_bad("#e6ecef")
    im = a.imshow(m, aspect="auto", vmin=-scale, vmax=scale, cmap=cmap, interpolation="nearest")
    y, x = np.where(q < 0.05)
    a.scatter(x, y, s=8, color="black", lw=0)
    a.set_xticks(
        range(len(cols)),
        labels,
        rotation=rot,
        ha="right" if rot else "center",
        rotation_mode="anchor",
    )
    a.set_yticks(range(len(rows)), levels)
    a.tick_params(length=0)
    a.spines[:].set_visible(False)
    return im


def cb(p, im, xy, v, label):
    b = p.sub(xy)
    c = p.fig.colorbar(im, cax=b, orientation="horizontal", ticks=[-v, 0, v])
    c.outline.set_visible(False)
    b.text(-0.14, 0.5, label, transform=b.transAxes, va="center", ha="right")


cols = {"Skin": PURPLE, "Joint": TEAL, "Gut": RED, "All": BLUE}
vess = ["Junctions", "Adhesion", "CXCL9/10"]
glist = ["CLDN5", "ESAM", "CDH5", "JAM2", "VCAM1", "SELE", "SELP", "ICAM1", "CXCL9", "CXCL10"]
tissue = ["Skin", "Joint", "Gut", "All"]
gaps = ["Vascular vs adhesion", "Vascular vs CXCL", "Residency vs T17", "Complement vs CXCL"]
