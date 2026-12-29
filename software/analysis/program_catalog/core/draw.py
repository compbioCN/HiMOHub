from himofig import *
from info import *
from matplotlib.colors import LinearSegmentedColormap as Cmap
from matplotlib import patheffects as pe
from scipy.stats import zscore
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D

seq = Cmap.from_list("s", ["#FAFBF9", "#A1D7D6", "#3C94A1", "#35437C"])
div = Cmap.from_list("d", ["#276D9F", "#92C7E3", "#FAFAF6", "#F6B677", "#C53E35"])
rows = []
out = []


def finish(p, L, t, s):
    assert len(L) == len(p.rects), (p.name, len(L), len(p.rects))
    for k, (f, l) in zip(p.rects, L):
        if not isinstance(f, Path):
            f = U / f
        assert f.exists(), f
        rows.append((p.name, p.name + k, os.path.relpath(f, R), l))
    out.append((p.name, t, s))
    p.save()


def record(sub):
    for name, x, c in [
        ("panels", rows, "figure panel data legend"),
        ("results", out, "figure title summary"),
    ]:
        pd.DataFrame(x, columns=c.split()).to_csv(
            R / "core" / (name + sub + ".tsv"), sep="\t", index=False
        )


def cb(p, x, y, w, cmap, bounds, ticks=None):
    a = p.sub((x, y, w, 1.6))
    c = p.fig.colorbar(
        mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(*bounds), cmap=cmap),
        cax=a,
        orientation="horizontal",
        ticks=ticks or bounds,
    )
    c.outline.set_visible(False)
    a.tick_params(length=0, pad=1)


def key(a, k, cols, n=2, pos=(0.5, 1.02)):
    a.legend(
        [Line2D([], [], marker="o", color=c, lw=0, ms=4) for c in cols],
        k,
        ncol=n,
        loc="lower center",
        bbox_to_anchor=pos,
        handlelength=0.7,
        columnspacing=0.7,
        borderaxespad=0,
        labelspacing=0.2,
        handletextpad=0.25,
        borderpad=0,
    )


def mat(a, t, b, cm=div, rot=53, mark=False):
    a.pcolormesh(
        np.arange(t.shape[1] + 1) - 0.5,
        np.arange(t.shape[0] + 1) - 0.5,
        t.values,
        cmap=cm,
        vmin=b[0],
        vmax=b[1],
        linewidth=0,
    )
    a.invert_yaxis()
    a.set_yticks(range(t.shape[0]), t.index)
    a.set_xticks(
        range(t.shape[1]),
        t.columns,
        rotation=rot,
        ha="right" if rot else "center",
        rotation_mode="anchor",
    )
    a.tick_params(length=0, pad=1.8)
    for s in a.spines.values():
        s.set_visible(False)
    if mark:
        a.set_yticks(np.arange(0.5, len(t) - 1), minor=True)
        a.grid(axis="y", which="minor", color="white", lw=0.75)
        a.tick_params(which="minor", length=0)


def nf(a, v=False):
    (a.axvline if v else a.axhline)(0, ls=(0, (2, 2)), color="#485461", lw=0.58, zorder=0)


abbr = {
    "MonoMac": "MNP",
    "Oligodendrocyte": "Oligo",
    "Endothelial": "Endo",
    "Fibroblast": "Fibro",
    "Astrocyte": "Astro",
    "Epithelial": "Epi",
    "Microglia": "MG",
    "Neuron": "Neuron",
    "Neutrophil": "Neut",
    "Hepatocyte": "Hep",
    "Adipocyte": "Adipo",
    "Platelet": "Plt",
}


def short(t):
    cl, _, k = t.partition(".")
    return abbr.get(cl, cl) + (" " + k if k else "")
