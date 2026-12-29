import os
from pathlib import Path
import numpy as np, pandas as pd, fitz
import matplotlib as mpl
from matplotlib import pyplot as plt, font_manager
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

D = Path(__file__).resolve().parent
O = D / "public"
for f in ["ARIAL.TTF", "ARIALBD.TTF"]:
    font_manager.fontManager.addfont(os.environ["ARIAL_DIR"] + "/" + f)
for w in ["normal", "bold"]:
    path = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight=w), fallback_to_default=False
    )
    assert "arial" in Path(path).name.lower()
mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "axes.labelsize": 10,
        "legend.fontsize": 9,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "text.color": "black",
        "axes.labelcolor": "black",
        "xtick.color": "black",
        "ytick.color": "black",
        "xtick.major.pad": 2,
        "ytick.major.pad": 2,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
    }
)
blue = "#276D9F"
red = "#E05F48"
teal = "#60A897"
purple = "#726BAE"
lt = "#8AB6D6"
gold = "#EA945A"
light = "#E6ECF2"
div = LinearSegmentedColormap.from_list("div", [blue, "#FEFFFF", red])
pos = LinearSegmentedColormap.from_list("pos", ["#F7FBFF", lt, blue])


def read(n):
    return pd.read_table(O / (n + ".tsv"), dtype={"dx": str, "dxA": str, "dxB": str})


def page(height):
    global fig, W, H
    W, H = 182, height
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))


def ax(x, t, w, h):
    return fig.add_axes([x / W, 1 - (t + h) / H, w / W, h / H])


def text(x, y, s, size=9, b=False, ha="center", **kw):
    fig.text(
        x / W, 1 - y / H, s, ha=ha, va="center", size=size, weight="bold" if b else "normal", **kw
    )


def tag(x, y, s):
    text(x, y, s, 14, True)


def qfmt(q):
    return "q < 0.001" if q < 0.001 else f"q = {q:.3f}"


def end(n):
    fig.savefig(O / (n + ".pdf"))
    plt.close(fig)
    p = fitz.open(O / (n + ".pdf"))
    a = p[0]
    fonts = {f[3].split("+")[-1] for f in a.get_fonts()}
    print(n, fonts)
    assert not a.get_images() and all("Arial" in s for s in fonts)
    for block in a.get_text("dict")["blocks"]:
        for line in block["lines"]:
            for z in line["spans"]:
                assert z["color"] == 0 and z["size"] >= 8.99
                r = fitz.Rect(z["bbox"])
                if r.x0 < 0 or r.y0 < 0 or r.x1 > a.rect.width or r.y1 > a.rect.height:
                    print("out", z["text"], r)
    a.get_pixmap(matrix=fitz.Matrix(1.9, 1.9)).save(D / "private" / (n + ".png"))


def grid(a, values, qs, lim, cmap=div):
    for (i, j), v in np.ndenumerate(values):
        color = cmap((v - lim[0]) / (lim[1] - lim[0])) if np.isfinite(v) else "#E6EAF0"
        a.add_patch(
            Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=color, edgecolor="white", lw=0.55)
        )
        if qs[i, j] < 0.05:
            a.scatter(j, i, s=9, c="k", lw=0, zorder=4)
    a.tick_params(axis="both", length=0)
    a.spines[:].set_visible(False)
    a.set_xlim(-0.5, values.shape[1] - 0.5)
    a.set_ylim(values.shape[0] - 0.5, -0.5)


def key(x, y, w, lim, cmap, ticks):
    a = ax(x, y, w, 2.35)
    for j in range(110):
        a.add_patch(Rectangle((j / 110, 0), 0.017, 1, color=cmap(j / 109), lw=0))
    a.set_xticks([(z - lim[0]) / (lim[1] - lim[0]) for z in ticks], [f"{v:g}" for v in ticks])
    a.set_yticks([])
    a.tick_params(length=1.6)
    a.spines[:].set_visible(False)
    a.set(xlim=(0, 1), ylim=(0, 1))


def forest(a, y, r, cl, marker="o", size=4.5, **kw):
    v = r[0]
    a.errorbar(
        v,
        y,
        xerr=[[v - r[1]], [r[2] - v]],
        ms=size,
        marker=marker,
        color=cl,
        lw=1.25,
        capsize=2,
        **kw,
    )


def legend(x, t, names, cs, dx):
    for i, (name, c) in enumerate(zip(names, cs)):
        a = ax(x + i * dx, t - 1.4, 3, 3)
        a.scatter(0.5, 0.5, s=26, c=c, lw=0)
        a.axis("off")
        text(x + i * dx + 4, t, name, ha="left")


pairs = [
    ("IFN response", "Vascular response"),
    ("IFN response", "Early response"),
    ("Early response", "Cytotoxicity"),
    ("OSM / HBEGF", "Cytotoxicity"),
]
pn = ["IFN vs ICAM1", "IFN vs early", "Early vs cytotoxic", "OSM vs cytotoxic"]


def get(h, i):
    a, b = pairs[i]
    return h[(h["first"] == a) & (h.second == b)]


def multi():
    page(238)
    tag(3, 4, "A")
    text(51, 4, "Coordination across cell lineages", 10, True)
    h = read("paired_replication")
    order = [
        "IFN response",
        "Vascular response",
        "Early response",
        "Cell stress",
        "OSM / HBEGF",
        "Cytotoxicity",
        "S100 response",
        "Cell cycle",
        "CHI3L2 response",
        "IL4I1 / IDO1",
        "Scavenger receptors",
    ]
    short = [
        "IFN",
        "ICAM1",
        "Early",
        "Stress",
        "OSM",
        "Cytotoxic",
        "S100",
        "Cell cycle",
        "CHI3L2",
        "IL4I1",
        "Scavenger",
    ]
    v = np.full((11, 11), np.nan)
    q = v.copy()
    for t in h[h.metric.isin(["intensity", "bias"])].itertuples():
        i, j = sorted([order.index(t.label_1), order.index(t.label_2)])
        if t.metric == "bias":
            i, j = j, i
        v[i, j] = t.r_test
        q[i, j] = t.q_joint
    a = ax(20, 11, 68, 65)
    grid(a, v, q, (-0.06, 0.42), pos)
    a.set_yticks(range(11), short)
    a.set_xticks(range(11), short, rotation=54, ha="right", rotation_mode="anchor")
    text(53, 95, "Mean r", ha="right")
    key(56, 93, 29, (-0.06, 0.42), pos, [0, 0.2, 0.4])
    text(20, 9, "Bias", 9, True, ha="left")
    text(28, 9, "below diagonal", ha="left")
    text(56, 9, "Intensity", 9, True, ha="left")
    text(70, 9, "above", ha="left")
    tag(96, 4, "B")
    text(140, 4, "Matched donor profiles", 10, True)
    u = read("overall_per_source")
    a = ax(106, 11, 72, 31)
    for j, (split, col) in enumerate([("Discovery", blue), ("Held out", teal)]):
        t = u[u.split.eq(split)]
        for r in t.itertuples():
            a.plot(
                [3 * j, 3 * j + 1],
                [r.bias, r.intensity],
                color=col,
                alpha=0.39,
                lw=0.85,
                marker="o",
                markersize=2.2,
            )
        a.plot(
            [3 * j, 3 * j + 1],
            [t.bias.mean(), t.intensity.mean()],
            color="k",
            marker="o",
            ms=3.5,
            lw=1.5,
        )
        a.text(
            3 * j + 0.5,
            0.59,
            "31 sources" if j == 0 else "13 held out",
            ha="center",
            va="center",
            weight="bold",
        )
        a.text(3 * j + 0.5, 0.515, "q < 0.001", ha="center", va="center")
    a.set(
        xticks=[0, 1, 3, 4],
        xticklabels=["Bias", "Intensity"] * 2,
        xlim=(-0.38, 4.58),
        ylim=(-0.05, 0.64),
        yticks=[0, 0.2, 0.4],
        ylabel="Mean r",
    )
    tag(96, 54, "C")
    text(140, 54, "Replicated response biases", 10, True)
    a = ax(126, 64, 52, 27)
    a.spines["left"].set_visible(False)
    a.axvline(0, color="black", lw=0.7)
    for r in h.query("metric=='bias' and q_joint<.05").itertuples():
        i = pairs.index((r.label_1, r.label_2))
        for b, col, dy in [("train", blue, -0.15), ("test", teal, 0.15)]:
            forest(a, i + dy, [getattr(r, v + "_" + b) for v in ["r", "low", "high"]], col)
    a.set(
        ylim=(3.5, -0.5),
        yticks=range(4),
        yticklabels=pn,
        xlim=(-0.01, 0.51),
        xticks=[0, 0.2, 0.4],
        xlabel="Mean r across sources",
    )
    a.tick_params(axis="y", length=0)
    legend(119, 59, ["Discovery", "Held out"], [blue, teal], 31)
    tag(3, 107, "D")
    text(43, 107, "Disease and tissue effects", 10, True)
    d = read("bulk_context")
    dx = [
        "RA synovium",
        "SLE blood",
        "SLE PBMC",
        "CD colon",
        "CD ileum",
        "UC colon",
        "MASH liver",
        "Asthma airway",
        "Asthma blood",
        "Asthma nose",
        "Asthma PBMC",
        "Asthma sputum",
        "COPD lung",
        "Psoriasis skin",
        "Atopic skin",
        "HS skin",
        "Endometrium",
        "Gingiva",
        "Sepsis blood",
    ]
    sites = list(d[["dx", "site"]].drop_duplicates().itertuples(index=False, name=None))
    assert len(dx) == len(sites) and sites[5] == ("02.02", "Colon")
    z = np.full((len(dx), 8), np.nan)
    q = z.copy()
    for r in d.itertuples():
        i = sites.index((r.dx, r.site))
        j = pairs.index((r.first, r.second)) + 4 * int(r.metric == "bias")
        z[i, j] = r.effect
        q[i, j] = r.q
    a = ax(30, 119, 52, 89)
    grid(a, z, q, (-1.6, 1.6))
    a.axvline(3.5, color="white", lw=2.7)
    a.set_yticks(range(len(dx)), dx)
    a.set_xticks(
        range(8),
        ["IFN vs ICAM1", "IFN vs early", "Early vs CTL", "OSM vs CTL"] * 2,
        rotation=62,
        ha="right",
        rotation_mode="anchor",
    )
    text(43, 115, "Intensity", 9, True)
    text(69, 115, "Bias", 9, True)
    text(9, 231, "Case effect (SD)", ha="left")
    key(44, 229, 37, (-1.6, 1.6), div, [-1.6, 0, 1.6])
    tag(89, 107, "E")
    text(138, 107, "Bias and tissue programs", 10, True)
    d = read("bridge").query('term=="bias"')
    branches = [
        "Early stress",
        "S100 and complement",
        "Cytotoxic and CD1",
        "ITLN2 and PDPN",
        "CA2 and PLVAP",
    ]

    def mat(t):
        return np.array([get(d, i).set_index("branch").loc[branches, t] for i in range(4)]).T

    a = ax(126, 115, 52, 31)
    grid(a, mat("rho"), mat("q"), (-0.38, 0.38))
    a.set_yticks(
        range(5),
        ["Early stress", "S100, complement", "Cytotoxic, CD1", "ITLN2, PDPN", "CA2, PLVAP"],
    )
    a.set_xticks(
        range(4),
        ["IFN vs ICAM1", "IFN vs early", "Early vs CTL", "OSM vs CTL"],
        rotation=44,
        ha="right",
        rotation_mode="anchor",
    )
    text(88, 164, "Spearman ρ", ha="left")
    key(113, 163, 35, (-0.38, 0.38), div, [-0.3, 0, 0.3])
    text(154, 165, "●  q < 0.05", ha="left")
    tag(89, 177, "F")
    text(139, 177, "Psoriasis skin versus UC colon", 10, True)
    d = read("bulk_head_to_head").query(
        'dxA=="02.02" and siteA=="Colon" and dxB=="06.01" and siteB=="Skin"'
    )
    a = ax(123, 189, 55, 35)
    a.axvline(0, color="k", lw=0.65)
    for r in d.itertuples():
        i = pairs.index((r.first, r.second))
        j = r.metric == "bias"
        forest(a, i + (0.16 if j else -0.16), [-r.delta, -r.high, -r.low], red if j else blue)
        if r.q < 0.05:
            a.text(-r.low + 0.065, i + 0.16, "*", va="center", ha="left", fontsize=11)
    a.set(
        ylim=(3.5, -0.5),
        yticks=range(4),
        yticklabels=pn,
        xlim=(-1.88, 1.75),
        xticks=[-1.5, -0.75, 0, 0.75, 1.5],
        xlabel="Difference in case effects (SD)",
    )
    a.tick_params(axis="y", length=0)
    legend(123, 183, ["Intensity", "Bias"], [blue, red], 31)
    end("Shared_responses")


if __name__ == "__main__":
    multi()
