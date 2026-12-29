from common import *
from himofig import *
from matplotlib import patheffects as pe
from matplotlib.colors import LinearSegmentedColormap as Cmap, Normalize, to_rgba
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from scipy.stats import zscore

cmap = Cmap.from_list("effects", [BLUE, "#9CC9E1", "#FAF8F6", "#F4AE88", RED])
seq = Cmap.from_list("count", ["#F2F5FB", "#9FD4D3", "#2A86A3", "#393775"])
W = [pe.withStroke(linewidth=2, foreground="white")]
audit = src.parent / "HiMOHub_step9_design/blueprint/audit"


def df(p):
    return pd.read_csv(
        p, sep="\t", dtype={"dx": str, "source": str, "disease_id": str}, keep_default_na=False
    )


def details(p, items):
    assert len(items) == len(p.rects)
    write(
        pd.DataFrame(
            [[p.name + k, *r] for k, r in zip(p.rects, items)],
            columns="panel source data legend".split(),
        ),
        "viz/" + p.name + "_panels.tsv",
    )
    p.save()


def simpl(a, spines=("top", "right", "left", "bottom")):
    for s in spines:
        a.spines[s].set_visible(False)
    a.tick_params(length=0, pad=2)


def line(a, vert=False):
    (a.axvline if vert else a.axhline)(0, lw=0.65, c="black", ls=(0, (3, 2)), zorder=-5)


def hbar(a, names, v, lab="", colors=BLUE, values=True, ext=1.3):
    y = np.arange(len(v))
    a.barh(y, v, height=0.64, color=colors)
    a.set_yticks(y, names)
    a.set_ylim(len(v) - 0.35, -0.65)
    a.set_xlim(0, max(v) * ext)
    if values:
        for j, x in enumerate(v):
            a.text(
                x + max(v) * 0.027,
                j,
                f"{x:,}" if isinstance(x, (int, np.integer)) else f"{x:.1f}",
                va="center",
                size=9,
            )
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(3, integer=True))
    if lab:
        a.set_xlabel(lab)
    else:
        a.spines["bottom"].set_visible(False)
        a.set_xticks([])


def dots(a, mat, sz, cm=seq, lim=(0, 1), maxs=80):
    y, x = np.indices(mat.shape)
    v = mat.to_numpy()
    m = np.isfinite(v)
    a.scatter(
        x[m], y[m], s=sz[m] * maxs, c=v[m], cmap=cm, vmin=lim[0], vmax=lim[1], edgecolors="none"
    )
    a.set_yticks(range(len(mat)), mat.index)
    a.set_xticks(
        range(len(mat.columns)), mat.columns, rotation=52, ha="right", rotation_mode="anchor"
    )
    a.set(xlim=(-0.58, mat.shape[1] - 0.42), ylim=(len(mat) - 0.47, -0.53))
    simpl(a)


def grid(a, M, lim=(-1, 1), cm=cmap, txt=False, rot=45):
    v = M.to_numpy().astype(float)
    a.pcolormesh(
        v, cmap=cm, vmin=lim[0], vmax=lim[1], edgecolors="white", linewidth=0.45, snap=True
    )
    a.set_yticks(np.arange(len(M)) + 0.5, M.index)
    a.set_xticks(
        np.arange(len(M.columns)) + 0.5,
        M.columns,
        rotation=rot,
        ha="right" if rot else "center",
        rotation_mode="anchor",
    )
    a.invert_yaxis()
    simpl(a)
    if txt:
        for i, j in zip(*np.where(np.isfinite(v))):
            a.text(
                j + 0.5,
                i + 0.5,
                str(int(v[i, j])),
                ha="center",
                va="center",
                size=9,
                color="white",
                path_effects=W,
            )
            a.text(
                j + 0.5, i + 0.5, str(int(v[i, j])), ha="center", va="center", size=9, color="black"
            )


def key(p, box, cmap, lim, ticks=None, fmt=None):
    a = p.sub(box)
    a.imshow(np.linspace(0, 1, 256)[None, :], extent=(*lim, 0, 1), aspect="auto", cmap=cmap)
    a.set_yticks([])
    a.set_xticks(ticks or lim)
    if fmt:
        a.set_xticklabels(fmt)
    simpl(a)


def legend(a, labels, cols, loc="best", ncol=1, **kw):
    return a.legend(
        [Line2D([], [], ls="none", marker="o", color=c, ms=5) for c in cols],
        labels,
        loc=loc,
        ncol=ncol,
        handlelength=0.7,
        columnspacing=0.85,
        labelspacing=0.27,
        **kw,
    )


def fit(a, names, M, colors=BLUE, xlab="Difference (SD)", ms=4):
    line(a, True)
    ys = np.arange(len(names))
    for i, (b, l, h) in enumerate(M):
        c = colors if isinstance(colors, str) else colors[i]
        a.plot([l, h], [i, i], c=c, lw=1.3)
        a.plot(b, i, "o", color=c, ms=ms)
    a.set_yticks(ys, names)
    a.set_ylim(len(ys) - 0.37, -0.63)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.set_xlabel(xlab)
    a.xaxis.set_major_locator(MaxNLocator(4))


def box(a, v, names, cols, lab="", jitter=True, rot=0):
    rng = np.random.default_rng(861)
    for i, (x, c) in enumerate(zip(v, cols)):
        x = np.array(x)
        x = x[np.isfinite(x)]
        if jitter:
            a.scatter(
                i + rng.uniform(-0.24, 0.24, len(x)), x, color=c, alpha=0.53, s=5, linewidth=0
            )
        a.boxplot(
            [x],
            positions=[i],
            widths=0.46,
            patch_artist=True,
            boxprops=dict(facecolor=to_rgba(c, 0.47), edgecolor="black", linewidth=0.7),
            medianprops=dict(color="black", lw=1.15),
            whiskerprops=dict(lw=0.7),
            capprops=dict(lw=0.7),
            showfliers=False,
            manage_ticks=False,
        )
    a.set_xticks(
        range(len(v)), names, rotation=rot, ha="right" if rot else "center", rotation_mode="anchor"
    )
    a.set_xlim(-0.55, len(v) - 0.45)
    a.set_ylabel(lab)
    a.yaxis.set_major_locator(MaxNLocator(4))


def emb(a, k, labels=()):
    a.imshow(
        np.load("viz/" + k + ".npy"),
        extent=(0, 100, 100, 0),
        interpolation="lanczos",
        aspect="auto",
    )
    a.set_axis_off()
    for text, x, y in labels:
        a.text(x, y, text, size=9, color="white", path_effects=W, ha="center", va="center")
        a.text(x, y, text, size=9, color="black", ha="center", va="center")


def tag(x):
    return x.split("_")[0]


blood = [
    "218acb_blood",
    "789ad8_blood",
    "d18736_blood",
    "a199ca_blood",
    "cdabcf_blood",
    "267033_blood",
]
bloodlab = ["SLE", "RA 1", "RA 2", "JDM", "Sepsis", "MASLD"]


def at(v, cols):
    return v.set_index("p").loc[cols].reset_index()
