from source import *
from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

rng = np.random.default_rng(481)
LIGHT = "#D7E3EB"
INK = "#20394D"
PINK = "#F8D0BD"
CM = LinearSegmentedColormap.from_list("himo", [LIGHT, PAL[14], BLUE, PURPLE, PAL[11], RED])
DIV = LinearSegmentedColormap.from_list("div", [BLUE, "#FAFAFA", RED])
POS = LinearSegmentedColormap.from_list("pos", ["#FAFCFD", "#A6D4E6", BLUE])


class Sheet(Page):
    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self.man = []

    def ax(self, letter, box, title, pad, data, source, legend):
        files = [os.path.relpath(file0(tt), here.parent) for tt in data.split()]
        self.man.append([self.name, self.name + letter, files[0], legend, source, ";".join(files)])
        return self.panel(letter, box, title, pad)

    def save(self):
        super().save()
        pd.DataFrame(
            self.man, columns=["figure", "panel", "data", "legend", "source", "files"]
        ).to_csv(here / (self.name + ".tsv"), sep="\t", index=False)


def heat(a, x, cols, rows, v, S=DIV, m=None, rot=0, nt=3):
    m = (-v if S == DIV else 0) if m is None else m
    im = a.imshow(
        np.asarray(x, dtype=float), aspect="auto", interpolation="nearest", cmap=S, vmin=m, vmax=v
    )
    a.set_xticks(range(len(cols)), cols, rotation=rot, ha="right" if rot else "center")
    a.set_yticks(range(len(rows)), rows)
    a.tick_params(length=0, pad=2)
    [q.set_visible(False) for q in a.spines.values()]
    for i in np.arange(0.5, len(rows) - 1):
        a.axhline(i, lw=0.48, color="white")
    for i in np.arange(0.5, len(cols) - 1):
        a.axvline(i, lw=0.48, color="white")
    bar(a, im, np.linspace(m, v, nt))


def bar(a, im, ticks):
    x, y, w, h = a.get_position().bounds
    z = a.figure.add_axes((x + w + 0.008, y + 0.07 * h, 0.010, h * 0.86))
    cb = a.figure.colorbar(im, cax=z, ticks=ticks)
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=1.2, pad=1.5)


def dots(ax, x, y, c, ms=16, **kw):
    return ax.scatter(x, y, s=ms, c=c, edgecolor="white", lw=0.3, zorder=4, **kw)


def key(ax, items, x=0.5, y=1, ncol=2, ms=5, lines=False, loc="lower center", space=0.85):
    h = [
        Line2D(
            [],
            [],
            color=col,
            lw=1.3 if lines else 0,
            marker="o",
            ms=ms,
            markeredgewidth=0,
            label=lab,
        )
        for lab, col in items
    ]
    return ax.legend(
        handles=h,
        handlelength=1.25 if lines else 0.7,
        loc=loc,
        bbox_to_anchor=(x, y),
        ncol=ncol,
        columnspacing=space,
        borderaxespad=0,
        borderpad=0.15,
        handletextpad=0.25,
        labelspacing=0.18,
    )


def strip(ax, arr, colors, labels, ylabel, sz=17, median=False):
    for i, (v, c) in enumerate(zip(arr, colors)):
        v = np.asarray(v)
        x = i + rng.uniform(-0.155, 0.155, len(v))
        dots(ax, x, v, c, sz, alpha=0.9)
        q = np.median(v) if median else np.mean(v)
        ax.plot([i - 0.26, i + 0.26], [q, q], lw=1.55, c="black", zorder=6)
    ax.set_xticks(range(len(arr)), labels)
    ax.set_xlim(-0.48, len(arr) - 0.52)
    ax.set_ylabel(ylabel)


def forest(ax, ys, frame, c, var="effect", ms=17):
    ax.hlines(ys, frame.lo, frame.hi, lw=1.2, color=c)
    dots(ax, frame[var], ys, c, ms)


def cv(ax, r, txt, loc=(0.03, 0.96)):
    ax.text(*loc, txt + f"{r:.2f}", ha="left", va="top", transform=ax.transAxes)


def density(ax, x, y, bins=60):
    return ax.hexbin(
        x, y, gridsize=bins, mincnt=1, bins="log", cmap=CM, linewidths=0.08, rasterized=True
    )


def div0(ax, xy="xy"):
    if "x" in xy:
        ax.axvline(0, color="#899EAE", linewidth=0.6, zorder=0)
    if "y" in xy:
        ax.axhline(0, color="#899EAE", linewidth=0.6, zorder=0)


def pair(ax, t, c, offset=0):
    for _, z in t.iterrows():
        ax.plot([offset, offset + 1], [z["0"], z["1"]], color=c, lw=0.9, alpha=0.8)
    for ii in [0, 1]:
        dots(ax, np.full(len(t), offset + ii), t[str(ii)], c, 18)


def note(p, letter, txt, side=0, dy=2.05):
    """Small statistical labels in the heading line. All dimensions in mm."""
    x, y, w, h = p.rects[letter]
    p.fig.text(
        (x + w - 1 + side) / p.w,
        1 - (y + dy) / p.h,
        txt,
        ha="right",
        va="top",
        size=9,
        color="black",
    )
