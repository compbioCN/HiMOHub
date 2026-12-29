from himofig import *
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from matplotlib.patches import FancyBboxPatch
from pathlib import Path
import json, os, csv

HERE = Path(__file__).resolve().parent


def grid(ax, z=0):
    ax.axvline(z, c="black", lw=0.55, ls="--", zorder=0)


def logticks(a, ticks, vals=None):
    a.set_major_locator(FixedLocator(ticks))
    a.set_major_formatter(FixedFormatter(vals if vals else ticks))
    a.set_minor_locator(NullLocator())


def legend(a, loc="upper right", **kw):
    pars = dict(loc=loc, handlelength=1.05, columnspacing=0.95, labelspacing=0.25, borderpad=0.12)
    a.legend(**{**pars, **kw})


def mark(ax, x, y, word, ha="left", **kw):
    ax.text(x, y, word, ha=ha, va="center", transform=ax.transAxes, **kw)


def forest(ax, data, yy, color, label=None, shape="o"):
    b = data.effect.to_numpy()
    lo = b - data.lo.to_numpy()
    hi = data.hi.to_numpy() - b
    ax.errorbar(b, yy, xerr=[lo, hi], fmt=shape, c=color, capsize=1.5, lw=1.15, label=label)


def stack(ax, frac, labs, keys, colors, marks=None):
    starts = np.zeros(len(labs))
    ys = np.arange(len(labs))
    for z, tag, col in zip(np.array(frac).T, keys, colors):
        ax.barh(ys, z, left=starts, color=col, edgecolor="white", lw=0.5, height=0.70, label=tag)
        starts += z
    ax.set_yticks(ys, labels=labs)
    ax.set_ylim(len(ys) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    if marks is not None:
        for y, tag in enumerate(marks):
            ax.text(101, y, str(tag), va="center")
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])


O = HERE.parents[1] / "program_discovery/evaluation"
os.chdir(HERE)


def read(f):
    return pd.read_table(str(f) + ".tsv")


def bulk(f):
    return read(O / "bulk" / f)


def data(f):
    return read("data/" + f)
