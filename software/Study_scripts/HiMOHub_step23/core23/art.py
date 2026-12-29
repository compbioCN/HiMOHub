from himofig import *
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

D = HERE / "core23"
O = D / "public"
Q = D / "private"


def read(key):
    return pd.read_table(O / (key + ".tsv"))


def forest(a, data, names, colors, xlabel, emph=(), invert=False):
    a.axvline(0, color="black", lw=0.75, ls=(0, (2, 2)))
    for j, (_, v) in enumerate(data.iterrows()):
        col = colors[j]
        sig = v.q < 0.05
        a.plot([v.lo, v.hi], [j, j], color=col, lw=1.4 if j in emph else 1.05)
        a.plot(
            v.beta,
            j,
            marker="D" if j in emph else "o",
            ms=5 if j in emph else 4.2,
            mec=col,
            mfc=col if sig else "white",
        )
    a.set_yticks(range(len(names)), names)
    for j in emph:
        a.get_yticklabels()[j].set_weight("bold")
    a.set_ylim(len(names) - 0.45, -0.58)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    a.set_xlabel(xlabel)


def heat(p, a, df, lab, cols, rows, cb, scale=2, divs=(), sdiv=(), angle=55):
    cmap = LinearSegmentedColormap.from_list("rb", [BLUE, "#8AB6D6", "white", "#F4AD96", RED])
    cmap.set_bad("#e7e8ec")
    u = df.pivot(index="study", columns=lab, values="beta").reindex(index=rows, columns=cols)
    qa = df.pivot(index="study", columns=lab, values="q").reindex_like(u)
    im = a.imshow(u, cmap=cmap, vmin=-scale, vmax=scale, aspect="auto", interpolation="nearest")
    y, x = np.where(qa < 0.05)
    a.scatter(x, y, s=6, color="black", linewidths=0)
    for k in divs:
        a.axvline(k - 0.5, c="white", lw=1.5)
    for k in sdiv:
        a.axhline(k - 0.5, c="white", lw=1.6)
    a.set_xticks(range(len(cols)), cols, rotation=angle, ha="right", rotation_mode="anchor")
    a.set_yticks(range(len(rows)), rows)
    a.tick_params(length=0)
    for v in a.spines.values():
        v.set_visible(False)
    b = p.sub(cb)
    bar = p.fig.colorbar(im, cax=b, orientation="horizontal", ticks=[-scale, 0, scale])
    bar.outline.set_visible(False)
    b.text(-0.1, 0.5, "Change (SD)", transform=b.transAxes, va="center", ha="right")
    b.text(1.19, 0.5, "•  q < 0.05", transform=b.transAxes, va="center")


def done(p):
    p.save()
    print(qa_pdf.audit(p.name, HERE / "output")[0][:18])
