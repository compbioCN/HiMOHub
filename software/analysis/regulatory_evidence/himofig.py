"""Print-size multipanel drawing and export; layout in millimetres."""

import os, sys, csv, string, json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
from matplotlib.backends.backend_pdf import PdfPages

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PAL = [
    "#726BAE",
    "#C7AED5",
    "#F7DBF0",
    "#EA945A",
    "#60A897",
    "#F5BC6E",
    "#86A667",
    "#276D9F",
    "#6488B9",
    "#ACD48A",
    "#A5AA99",
    "#E5948E",
    "#E05F48",
    "#5D88BF",
    "#78C4D4",
    "#8AB6D6",
]
PURPLE, TEAL, GOLD, BLUE, RED = map(PAL.__getitem__, [0, 4, 5, 7, 12])
LINE = dict(
    pd.read_csv(ROOT / "reference_atlas/report/Atlas_global_lineages.tsv", sep="\t")
    .set_index("lineage")
    .color
)
for nm in ["ARIAL", "ARIALBD"]:
    fm.fontManager.addfont(
        str(
            Path(os.environ.get("HIMOHUB_ARIAL_DIR", str(Path.home() / "arial_fonts")))
            / (nm + ".TTF")
        )
    )
for face in ["normal", "bold"]:
    fp = fm.findfont(fm.FontProperties(family="Arial", weight=face), fallback_to_default=False)
    assert fm.get_font(fp).family_name == "Arial" and ("Bold" in fm.get_font(fp).style_name) == (
        face == "bold"
    ), fp
mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "font.size": 9,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.labelcolor": "black",
        "axes.labelsize": 10,
        "axes.labelpad": 2,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "axes.titlepad": 4,
        "axes.linewidth": 0.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "xtick.major.pad": 2.2,
        "ytick.major.pad": 2.2,
        "lines.linewidth": 1.15,
        "lines.markersize": 3.5,
        "legend.fontsize": 9,
        "legend.frameon": False,
        "legend.handletextpad": 0.4,
        "legend.borderaxespad": 0.25,
        "text.color": "black",
        "xtick.color": "black",
        "ytick.color": "black",
        "axes.unicode_minus": True,
        "savefig.dpi": 600,
        "svg.fonttype": "none",
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial",
        "mathtext.bf": "Arial:bold",
        "axes.prop_cycle": mpl.cycler(color=[BLUE, RED, TEAL, PURPLE, GOLD] + PAL),
    }
)


class Page:
    def __init__(self, name, height=235):
        self.name = name
        self.height = self.h = height
        self.width = self.w = 183
        self.fig = plt.figure(figsize=(self.w / 25.4, height / 25.4), dpi=140, layout=None)
        self.rects = {}
        self.titles = {}
        self.dir = HERE / "output" / name

    def sub(self, box):
        x, y, w, h = box
        return self.fig.add_axes([x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h])

    def panel(self, letter, box, title="", pad=(14, 9, 4, 12)):
        x, y, w, h = box
        l, t, r, b = pad
        assert (
            letter not in self.rects
            and w > l + r
            and h > t + b
            and x >= 0
            and x + w <= self.w + 0.01
            and y >= 0
            and y + h <= self.h + 0.01
        ), (letter, box, pad)
        self.rects[letter] = box
        self.titles[letter] = title
        self.fig.text(
            (x + 0.7) / self.w,
            1 - (y + 0.65) / self.h,
            letter,
            ha="left",
            va="top",
            size=14,
            weight="bold",
            color="black",
        )
        if title:
            self.fig.text(
                (x + 6.7) / self.w,
                1 - (y + 1.63) / self.h,
                title,
                ha="left",
                va="top",
                size=10,
                weight="bold",
                color="black",
            )
        return self.sub((x + l, y + t, w - l - r, h - t - b))

    def save(self):
        if self.name in ("F2", "F6", "F7", "S4", "S8", "S9", "S10"):
            from atlas13.display import clean

            clean(self.fig)
        self.dir.mkdir(parents=True, exist_ok=True)
        dest = self.dir / "panels"
        dest.mkdir(exist_ok=True)
        assert sorted(self.rects) == list(string.ascii_uppercase[: len(self.rects)])
        out = self.dir / self.name
        out.with_suffix(".json").write_text(
            json.dumps(
                dict(width=self.w, height=self.h, boxes=self.rects, titles=self.titles),
                ensure_ascii=False,
                indent=2,
                default=float,
            )
        )
        self.fig.savefig(out.with_suffix(".pdf"), dpi=600)
        self.fig.savefig(out.with_suffix(".png"), dpi=170)
        # Use the original vector drawing and export just the artists of each panel.
        artists = self.fig.axes + self.fig.texts + self.fig.artists + self.fig.legends
        state = [a.get_visible() for a in artists]
        for key, (x, y, w, h) in self.rects.items():
            for a, v in zip(artists, state):
                a.set_visible(v)
                if a in self.fig.axes:
                    bb = a.get_position()
                else:
                    bb = a.get_window_extent(self.fig.canvas.get_renderer()).transformed(
                        self.fig.transFigure.inverted()
                    )
                xx, yy = (bb.x0 + bb.x1) * 0.5 * self.w, (1 - (bb.y0 + bb.y1) * 0.5) * self.h
                a.set_visible(v and x <= xx < x + w and y <= yy < y + h)
            self.fig.savefig(
                dest / (self.name + key + ".pdf"),
                dpi=600,
                bbox_inches=Bbox.from_bounds(x / 25.4, (self.h - y - h) / 25.4, w / 25.4, h / 25.4),
            )
        for a, v in zip(artists, state):
            a.set_visible(v)
        plt.close(self.fig)
        print("Wrote", out, len(self.rects), flush=True)
