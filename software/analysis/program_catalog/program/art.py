from helpers import *
from himofig import Page, plt, mpl, PAL, TEAL, PURPLE, BLUE, RED, GOLD, LINE
from matplotlib import ticker, patches, path
import string

cmap = mpl.colors.LinearSegmentedColormap.from_list(
    "himo", ["#265487", "#8ab6d6", "#fbfaf5", "#f3a670", "#ba3646"]
)
teal = mpl.colors.LinearSegmentedColormap.from_list(
    "himo", ["#fbfaf5", "#a4dcd3", "#4a9d9c", "#274b7c"]
)
cols = [RED, BLUE, TEAL, PURPLE, GOLD, "#B64E86"]
C4 = {"PF004": BLUE, "PF011": RED, "PF014": PURPLE, "PF016": TEAL}
cl = {
    "T": "T",
    "MonoMac": "M",
    "MonoMac.05": "M5",
    "MonoMac.06": "M6",
    "B": "B",
    "Endothelial": "Endo",
    "Fibroblast": "Fib",
    "Mural": "Mural",
    "Microglia": "MG",
    "Astrocyte": "Astro",
    "Oligodendrocyte": "Oligo",
    "OPC": "OPC",
    "Epithelial": "Epi",
}
pn = {
    "0e5c75": "CD 1",
    "5e9d99": "CD 2",
    "a37f85": "CD LP",
    "fe4b89": "CD 3",
    "8e47ed": "CD 4",
    "218acb": "SLE",
    "cdabcf": "Sepsis",
    "789ad8": "RA 1",
    "d18736": "RA 2",
    "37a17b": "AD",
    "5c97ee": "ASCVD",
    "9f2226": "CF",
    "9fcb0b": "Gingiva",
    "df1edb": "SS",
    "267033": "MASLD",
    "8fbed3": "COPD",
    "a199ca": "JDM",
    "b0ef44": "Eczema",
}
S, L, C, D, Q = (
    "218acb_blood",
    "cdabcf_blood",
    "0e5c75_ileum",
    "5e9d99_ileum",
    "fe4b89_ileal_epithelium",
)
rng = np.random.default_rng(812)


def nick(x):
    return pn.get(x[:6], x[:4])


def mark(a, x, y, t, ha="left", va="top", **kw):
    return a.text(x, y, t, transform=a.transAxes, ha=ha, va=va, fontsize=9, **kw)


def ticks(a, x=3, y=4):
    if x:
        a.xaxis.set_major_locator(ticker.MaxNLocator(x, min_n_ticks=2, steps=[1, 2, 2.5, 5, 10]))
    if y:
        a.yaxis.set_major_locator(ticker.MaxNLocator(y, min_n_ticks=2, steps=[1, 2, 2.5, 5, 10]))


def hide(a):
    for s in a.spines.values():
        s.set_visible(False)
    a.tick_params(length=0)


def zero(a):
    a.axvline(0, zorder=-3, color="#97a6ac", lw=0.8, ls=(0, (2, 2)))


def dat(k):
    if k.endswith(".gz"):
        return read(k, here)
    return df(k)


def extract(name, x):
    put(x, name)
    return x


def scatter(a, x, y, case=None, xlab="", ylab="", size=6, fit=False, alpha=0.63):
    if case is None:
        case = np.ones(len(x), int)
    temp = np.asarray(case, int)
    a.scatter(x, y, c=[BLUE if not k else RED for k in temp], s=size, alpha=alpha, lw=0)
    if fit:
        zz = np.polyfit(x, y, 1)
        xx = np.quantile(x, [0.01, 0.99])
        a.plot(xx, np.polyval(zz, xx), c="k", lw=0.9, zorder=3)
    a.set(xlabel=xlab, ylabel=ylab)
    ticks(a)


def dots(a, t, lab, groups, color=None):
    color = color or [BLUE] + [RED] * (len(groups) - 1)
    for i, z in enumerate(t):
        c = color[i]
        z = np.asarray(z)
        z = z[np.isfinite(z)]
        if len(z) == 0:
            continue
        v = a.violinplot(z, [i], widths=0.88, showextrema=False)
        for body in v["bodies"]:
            body.set(facecolor=c, edgecolor=c, alpha=0.23, linewidth=0.7)
        a.scatter(i + rng.uniform(-0.20, 0.2, len(z)), z, s=5, c=c, lw=0, alpha=0.64)
        a.plot([i - 0.28, i + 0.28], np.repeat(np.median(z), 2), c="k", lw=1)
    a.set(
        xticks=np.arange(len(groups)),
        xticklabels=groups,
        ylabel=lab,
        xlim=(-0.55, len(groups) - 0.45),
    )
    ticks(a, None)


def forest(a, table, labels, xlabel="Effect (SD)", cs=BLUE, br=None, stat="q"):
    zero(a)
    cy = np.arange(len(table))
    if isinstance(cs, str):
        cs = [cs] * len(table)
    a.hlines(cy, table.lo, table.hi, lw=1.05, color=cs)
    a.scatter(table.beta, cy, s=16, c=cs, lw=0.35, ec="white", zorder=5)
    a.set(yticks=cy, yticklabels=labels, xlabel=xlabel, ylim=(len(table) - 0.44, -0.56))
    a.tick_params(axis="y", length=0)
    if br is not None:
        a.set_xlim(br)
    if stat in table:
        reserve(a)
        statvec(a, table[stat], cy, "q" if stat == "q" else "P")
    ticks(a, 3, None)


def pair(a, t, groups, labels, xlabel="Effect (SD)", cs=None, off=0.46):
    zero(a)
    cs = cs or [BLUE, RED, TEAL, PURPLE]
    cy = np.arange(len(labels))
    if "q" in t:
        reserve(a)
    for i, grp in enumerate(groups):
        z = t[t.group == grp].set_index("cat").reindex(labels)
        at = cy + (i - (len(groups) - 1) / 2) * off
        if "q" in t:
            statvec(a, z.q, at, header=i == 0)
        a.hlines(at, z.lo, z.hi, lw=1, color=cs[i])
        a.scatter(z.beta, at, s=13, c=cs[i], lw=0.25, ec="white", zorder=4)
    a.set(yticks=cy, yticklabels=labels, xlabel=xlabel, ylim=(len(labels) - 0.48, -0.54))
    a.tick_params(axis="y", length=0)
    ticks(a, 3, None)


def key(a, labs, cs=[BLUE, RED, PURPLE, TEAL], x=0, y=1.11, delta=0.5):
    for i, k in enumerate(labs):
        a.plot(x + i * delta, y, "o", ms=4.2, c=cs[i], transform=a.transAxes, clip_on=False)
        mark(a, x + i * delta + 0.066, y, k, va="center")


class Sheet:
    def __init__(self, name):
        self.q = Page(name, 247)
        self.name = name
        self.md = []

    def panel(self, box, title, src, txt, pad=(12, 9, 4, 12)):
        l = string.ascii_uppercase[len(self.md)]
        fn = "program/" + src + ("" if src.endswith(".gz") else ".tsv")
        assert (here.parent / fn).exists(), fn
        self.md.append(dict(figure=self.name, panel=self.name + l, data=fn, legend=txt))
        return self.q.panel(l, box, title, pad)

    def heat(
        self,
        box,
        title,
        src,
        txt,
        t,
        extent=(-1, 1),
        bar=None,
        pad=(17, 9, 12, 16),
        rot=45,
        mp=cmap,
    ):
        a = self.panel(box, title, src, txt, pad)
        hide(a)
        M = t.to_numpy().astype(float)
        ny, nx = M.shape
        m = a.pcolormesh(
            np.arange(nx + 1),
            np.arange(ny + 1),
            np.ma.masked_invalid(M),
            cmap=mp,
            vmin=extent[0],
            vmax=extent[1],
            edgecolors="white",
            lw=0.32,
        )
        a.set(
            xticks=np.arange(nx) + 0.5,
            yticks=np.arange(ny) + 0.5,
            yticklabels=list(t.index),
            ylim=(ny, 0),
        )
        a.set_xticklabels(
            list(t.columns), rotation=rot, ha="right" if rot else "center", rotation_mode="anchor"
        )
        x, y, w, h = box
        l, t, r, b = pad
        cb = self.q.sub((x + w - r + 1.3, y + t + 2, 1.85, h - t - b - 4))
        self.q.fig.colorbar(
            m, cax=cb, ticks=bar if bar else [extent[0], np.mean(extent), extent[1]]
        )
        cb.tick_params(labelsize=9, length=1.5, pad=1)
        cb.spines[:].set_visible(False)
        return a

    def save(self):
        self.q.save()
        put(pd.DataFrame(self.md), self.name + "_panels")


def ptxt(x, tag="P"):
    return (tag + " < 0.001") if x < 0.001 else (tag + " = " + "%.3f" % x).rstrip("0").rstrip(".")


def qtext(x):
    if not np.isfinite(x):
        return ""
    if x < 0.001:
        return "<0.001"
    if 0.0495 <= x < 0.05:
        return "<0.05"
    if x > 0.9995:
        return "1"
    return ("%.3f" % x).rstrip("0").rstrip(".")


def teststrip(a, v, tag="P", extra="", dy=0.075):
    mark(a, 0.5, 1 + dy, (extra + "  " if extra else "") + ptxt(v, tag), "center", "center")


def reserve(a, mm=11.1):
    b = a.get_position()
    a.set_position([b.x0, b.y0, b.width - mm / 183, b.height])


def statvec(a, values, at, tag="q", header=True, offset=10.8):
    r = 1 + offset / 183 / a.get_position().width
    if header:
        mark(a, r, 1.018, tag, "right", "bottom", weight="bold")
    for y, v in zip(at, values):
        if np.isfinite(v):
            a.text(
                r,
                y,
                qtext(v),
                transform=a.get_yaxis_transform(),
                ha="right",
                va="center",
                fontsize=9,
            )


def borders(a, tests, alpha=0.05):
    for i, j in zip(*np.where(np.asarray(tests) < alpha)):
        a.add_patch(
            patches.Rectangle((j + 0.06, i + 0.06), 0.88, 0.88, ec="black", fc="none", lw=0.72)
        )


def note(a, f, both=False):
    z = df("annotation_tests").set_index("panel").loc[f.md[-1]["panel"]]
    teststrip(
        a,
        z.pval,
        tag="Joint P" if f.name == "S2" else "P",
        extra="ρ = %.2f" % z.effect if both else "",
        dy=0.09,
    )
    f.md[-1]["legend"] += " P = %.3g, BH q = %.3g." % (z.pval, z.q)
