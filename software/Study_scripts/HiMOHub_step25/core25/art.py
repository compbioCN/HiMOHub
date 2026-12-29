from core23.art import *
from vascular import *
import re

D = HERE / "core25"
Q = D / "private"
O = D / "public"


def data(key):
    t = key.split("_")[0]
    folder = {
        "Origin25": "origin25",
        "Space25": "space25",
        "History25": "history25",
        "Vessel25": "core25",
    }
    if t not in folder:
        key = "Vessel25_" + key
        t = "Vessel25"
    return pd.read_table(HERE / folder[t] / "public" / (key + ".tsv"))


def qlab(q):
    return "q < 0.001" if q < 0.001 else "q = %.3f" % q


def mat(p, ax, z, ky, kx, r, c, rl, cl, cb, lab, lim=0.8, angle=50, sep=(), dot=True):
    zz = z.pivot(index=ky, columns=kx, values="beta").reindex(index=r, columns=c)
    assert np.isfinite(zz.to_numpy()).any()
    cm = LinearSegmentedColormap.from_list("pair", [BLUE, "#90C3DB", "white", "#F5AF9A", "#D84634"])
    cm.set_bad("#ECEFF2")
    if type(lim) == tuple:
        v1, v2 = lim
        cm = LinearSegmentedColormap.from_list("pos", ["white", "#A2D1D5", "#347CA1", "#27377B"])
    else:
        v1, v2 = -lim, lim
    im = ax.imshow(zz, cmap=cm, aspect="auto", interpolation="nearest", vmin=v1, vmax=v2)
    if dot:
        qt = z.pivot(index=ky, columns=kx, values="q").reindex_like(zz)
        j, i = np.where(qt < 0.05)
        ax.scatter(i, j, c="k", s=7, edgecolors="none")
    for y in sep:
        ax.axhline(y - 0.5, color="white", lw=1.3)
    ax.set_xticks(
        range(len(c)), cl, rotation=angle, ha="right" if angle else "center", rotation_mode="anchor"
    )
    ax.set_yticks(range(len(r)), rl)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    if cb:
        b = p.sub(cb)
        cb1 = p.fig.colorbar(im, cax=b, orientation="horizontal", ticks=[v1, (v1 + v2) / 2, v2])
        cb1.outline.set_visible(False)
        b.text(-0.12, 0.5, lab, transform=b.transAxes, va="center", ha="right")


def dotpairs(ax, v, labels, cols, yl):
    for j, color in enumerate(cols):
        ax.plot([j, j], v.iloc[:, j].quantile([0.25, 0.75]).to_numpy(), c=color, lw=3)
    for t in v.to_numpy():
        ax.plot(range(len(t)), t, c=BLUE, alpha=0.4, lw=0.7)
    for j, color in enumerate(cols):
        ax.scatter(np.full(len(v), j), v.iloc[:, j], s=10, color=color, zorder=2)
    ax.plot(range(len(cols)), v.mean(axis=0).to_numpy(), "-D", ms=4, color="black", lw=1.5)
    ax.set_xticks(range(len(cols)), labels)
    ax.set_xlim(-0.25, len(cols) - 0.75)
    ax.set_ylabel(yl)


def scatter(ax, df, col, xlab, ylab, q, sym="r", origin=True):
    x, y = df.iloc[:, 0], df.iloc[:, 1]
    xx = np.linspace(x.min(), x.max(), 100)
    if origin:
        ax.axvline(0, color="k", ls=":", lw=0.6)
        ax.axhline(0, color="k", ls=":", lw=0.6)
    ax.scatter(x, y, s=17, c=col, edgecolors="white", lw=0.3, zorder=4)
    ax.plot(xx, np.polyval(np.polyfit(x, y, 1), xx), color=col, lw=1.15)
    ax.text(0.5, 1.04, sym + " = %.2f, " % x.corr(y) + qlab(q), ha="center", transform=ax.transAxes)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))


def note(ax, msg, color="black", y=1.05):
    ax.text(0.5, y, msg, ha="center", c=color, transform=ax.transAxes)


org = ["Skin", "Joint", "Gut", "All"]
colors = dict(zip(org, [PURPLE, TEAL, RED, BLUE]))


def bysite(ax, names, frame, ys, cols, xlab):
    ax.axvline(0, c="k", lw=0.6, ls=":")
    for j, (lab, z) in enumerate(frame):
        for i, t in enumerate(z.itertuples()):
            y = i + (j - (len(frame) - 1) * 0.5) * 0.23
            ax.plot([t.lo, t.hi], [y, y], color=cols[j], lw=1.1)
            ax.plot(
                t.beta,
                y,
                "o",
                mec=cols[j],
                ms=4,
                mfc=cols[j] if t.q < 0.05 else "white",
                label=lab if not i else None,
            )
    ax.set_yticks(range(len(names)), names)
    ax.set_ylim(len(names) - 0.4, -0.57)
    ax.tick_params(axis="y", length=0)
    ax.spines.left.set_visible(False)
    ax.set_xlabel(xlab)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.45, ys),
        ncol=len(frame),
        columnspacing=0.65,
        handletextpad=0.16,
        handlelength=0.7,
        borderaxespad=0,
    )
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))


ilabel = ["T cells", "B cells", "Plasma", "Myeloid", "Cytotoxic", "Leukocytes", "Neutrophil", "IFN"]
vlab = [
    "J − A",
    "Junctions",
    "Adhesion",
    "EC genes",
    "Selectins",
    "ICAM/VCAM",
    "CXCL9/10",
    "A − EC",
    "J − EC",
    "Lymphatic",
    "Pericytes",
]
