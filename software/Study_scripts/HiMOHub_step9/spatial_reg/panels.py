from support import *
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
        ff = [
            D / (tt + ".tsv") if (D / (tt + ".tsv")).exists() else D / (tt + ".tsv.gz")
            for tt in data.split()
        ]
        assert all(q.exists() for q in ff), ff
        self.man.append(
            [self.name + letter, source, ";".join(str(f.relative_to(H)) for f in ff), legend]
        )
        return self.panel(letter, box, title, pad)

    def save(self):
        from qa import drawing

        drawing(self)
        super().save()
        pd.DataFrame(self.man, columns=["panel", "source", "data", "legend"]).to_csv(
            H / (self.name + ".tsv"), sep="\t", index=False
        )
        run = pd.concat(
            [
                read(H / (s + ".tsv"))
                for s in ["F4", "F5", "S5", "S6", "S8"]
                if (H / (s + ".tsv")).exists()
            ]
        )
        items = run.assign(data=run.data.str.split(";")).explode("data")
        items[["panel", "source", "data"]].to_csv(H / "panel_inputs.tsv", sep="\t", index=False)
        items.drop_duplicates("panel").to_csv(H / "panels.tsv", sep="\t", index=False)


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


def heat(ax, x, cols, rows, fmt=".0f", minv=0, maxv=100, cm=POS):
    ax.imshow(x, aspect="auto", vmin=minv, vmax=maxv, cmap=cm, interpolation="nearest")
    ax.set_xticks(np.arange(len(cols)), cols)
    ax.set_yticks(np.arange(len(rows)), rows)
    ax.tick_params(length=0, pad=3)
    [a.set_visible(False) for a in ax.spines.values()]
    for iy in range(x.shape[0]):
        for ix in range(x.shape[1]):
            if np.isfinite(x[iy, ix]):
                ax.text(ix, iy, format(x[iy, ix], fmt), ha="center", va="center", size=9)
    for i in np.arange(0.5, len(rows) - 1):
        ax.axhline(i, lw=0.75, color="white")
    for i in np.arange(0.5, len(cols) - 1):
        ax.axvline(i, lw=0.75, color="white")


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
