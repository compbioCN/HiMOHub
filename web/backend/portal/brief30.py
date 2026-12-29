"""Generate a per-study cell atlas and representative marker figure, using all named profiles."""
import os, sys, json
from pathlib import Path
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
from concurrent.futures import ProcessPoolExecutor

W = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(W.parent / "cellular_landscape"))
from perstudy import service as sc

for name in ["ARIAL", "ARIALBD"]:
    fm.fontManager.addfont(os.path.join(os.environ["HIMOHUB_ARIAL_DIR"], "") + name + ".TTF")
for weight in ["normal", "bold"]:
    assert "ARIAL" in fm.findfont(
        fm.FontProperties(family="Arial", weight=weight), fallback_to_default=False
    )
mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelsize": 10,
    }
)
dest = W / "index" / "study"
dest.mkdir(exist_ok=True)


def label(ax, t, x=0, y=1.025):
    ax.text(x, y, t, ha="left", va="bottom", weight="bold", fontsize=14, transform=ax.transAxes)


def draw(i):
    info = sc.info(i)
    count = info["n"]
    fields = info["fields"]["lineage"]
    k = len(fields)
    names = [v["label"] for v in fields]
    ns = np.array([v["n"] for v in fields])
    colors = [v["color"] for v in fields]
    with np.load(sc.path(i) / "layout.npz") as a:
        x, y, g = a["x"], a["y"], a["lineage"]
    assert len(x) == count and np.array_equal(np.bincount(g), ns)
    mark = json.loads((sc.path(i) / "markers.json").read_text())["lineage"]
    # Pick a separate leading marker per population when possible. A missing marker never removes a type.
    chosen = []
    target = min(
        26,
        sum(
            min(4 if k <= 6 else 2 if k <= 11 else 1, sum(r["label"] == t for r in mark))
            for t in names
        ),
    )
    for j, t in enumerate(names):
        for r in [a for a in mark if a["label"] == t and a["gene"] not in chosen][
            : (4 if k <= 6 else 2 if k <= 11 else 1)
        ]:
            if len(chosen) < target:
                chosen.append(r["gene"])
    if not chosen:
        chosen = info["genes"][:6]
    ix = [sc._GENEMAP[t.upper()] for t in chosen]
    with np.load(sc.path(i) / "lineage_agg.npz") as f:
        m = f["n"][ix].T
        pos = f["p"][ix].T
        su = f["s"][ix].T
    mu = su / m.clip(min=1)
    pct = pos / m.clip(min=1)
    h = max(3, k * 0.183 + 0.85)
    height = h + max(2.2, k * 0.183 + 0.1) + 1.85
    fig = plt.figure(figsize=(8.0, height))
    a = fig.add_axes([0.04, 1 - h / height, 0.414, (h - 0.56) / height])
    b = fig.add_axes([0.705, 1 - h / height, 0.27, (h - 0.56) / height])
    for j in range(k):
        take = g == j
        a.scatter(
            x[take],
            y[take],
            c=colors[j],
            s=max(0.12, min(4, 11500 / count)),
            linewidths=0,
            rasterized=True,
        )
    a.set_aspect("equal", adjustable="datalim")
    a.axis("off")
    label(a, "A", -0.044)
    a.text(
        0.07,
        1.045,
        f"{info['project'].split('/')[-1][:18]}   ({count:,})",
        transform=a.transAxes,
        fontsize=10,
        weight="bold",
    )
    b.barh(np.arange(k), 100 * ns / count, 0.72, color=colors)
    b.invert_yaxis()
    b.set_yticks(np.arange(k), labels=names)
    b.tick_params(axis="y", length=0)
    b.set_xlabel("Profiles (%)")
    label(b, "B", -0.715)
    c = fig.add_axes([0.276, 1.05 / height, 0.68, (height - h - 2.11) / height])
    yc, xc = np.indices(mu.shape)
    cmap = LinearSegmentedColormap.from_list("mean", ["#e3eff7", "#8ab6d6", "#316caa", "#622b79"])
    dots = c.scatter(
        xc.ravel(),
        yc.ravel(),
        s=1.8 + 101 * pct.ravel(),
        c=mu.ravel(),
        edgecolor="#415d7a",
        linewidths=0.23,
        cmap=cmap,
        vmin=0,
        vmax=max(0.05, float(mu.max())),
    )
    c.set_ylim(k - 0.5, -0.5)
    c.set_xlim(-0.5, len(ix) - 0.5)
    c.set_xticks(range(len(ix)), labels=chosen, rotation=58, ha="right")
    c.set_yticks(range(k), labels=names)
    c.tick_params(length=0)
    for s in c.spines.values():
        s.set_visible(False)
    label(c, "C", -0.373, 1 + 0.25 / (height - h - 2.11))
    ylegend = (height - h - 0.8) / height
    cb = fig.colorbar(
        dots,
        cax=fig.add_axes([0.26, ylegend, 0.14, 0.075 / height]),
        orientation="horizontal",
        ticks=[0, float(mu.max())],
        format="%.1f",
    )
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=1)
    fig.text(0.091, ylegend, "Mean expression", fontsize=10)
    fig.text(0.48, ylegend, "Detected (%)", fontsize=10)
    for j, v in enumerate([0.1, 0.5, 1.0]):
        fig.add_artist(
            mpl.lines.Line2D(
                [0.627 + j * 0.104],
                [ylegend + 0.045 / height],
                marker="o",
                color="#316caa",
                markersize=np.sqrt(1.8 + 101 * v),
                transform=fig.transFigure,
            )
        )
        fig.text(0.644 + j * 0.104, ylegend, str(int(v * 100)))
    fig.savefig(dest / f"{i}.pdf", dpi=380, bbox_inches="tight", pad_inches=0.07)
    fig.savefig(dest / f"{i}.png", dpi=135, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    return i


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as ex:
        for i in ex.map(draw, map(int, sys.argv[1:]) if len(sys.argv) > 1 else range(260)):
            if i % 20 == 0:
                print(i, flush=True)
