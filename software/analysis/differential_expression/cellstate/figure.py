import sys
from pathlib import Path

H = Path(__file__).resolve().parent
sys.path.insert(0, str(H.parent))
from himofig import *
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Polygon
from matplotlib.lines import Line2D
import qa_pdf

p = Page("STAT1", 234)
p.dir = H / "STAT1"
d = pd.read_table(H / "meta_input.tsv.gz")
a = d[d.cluster.eq("T") & d.tf.eq("STAT1")].copy()
a["clinical"] = a.id.map(
    {
        17: "SLE",
        10: "CD",
        36: "RA",
        5: "Sepsis",
        6: "Periodontitis",
        15: "SjD",
        41: "Rhinitis",
        1: "COPD",
        13: "AD",
        4: "JDM",
        259: "MASLD",
    }
)
sitenames = {
    "white blood cells": "Blood",
    "lung parenchyma": "Lung",
    "skin of body": "Skin",
    "mucosa of sigmoid colon": "Colon",
    "periodontal tissue": "Gingiva",
    "labial gland": "Gland",
}
ext = pd.read_table(H / "validation_all.tsv")
b = ext[ext.largest_source].copy()
b["clinical"] = b.clinical.replace({"Pediatric SLE": "pSLE", "Endometriosis": "Endom."})


def order(t):
    t["material"] = [sitenames.get(x, x[:1].upper() + x[1:]) for x in t.tissue]
    t["blood"] = t.material.isin(["Blood", "PBMC"])
    return t.sort_values(["blood", "clinical", "effective_n"], ascending=[False, True, False])


a = order(a)
b = order(b)
discovery = pd.read_table(H / "mean_shifts.tsv").iloc[0]
validate = pd.read_table(H / "validation_result.tsv").set_index("test")


def txt(ax, x, y, s, **kw):
    h = kw.pop("ha", "left")
    size = kw.pop("size", 9)
    return ax.text(x, y, s, color="black", size=size, ha=h, va="center", clip_on=False, **kw)


def forest(ax, t, meta, lo, hi, ticks):
    n = len(t)
    ax.set_xlim(0, 1)
    ax.set_ylim(n + len(meta) + 1.5, -1.8)
    ax.axis("off")
    xb = 0.584
    xe = 0.985

    def pos(x):
        return xb + (x - lo) * (xe - xb) / (hi - lo)

    txt(ax, 0.002, -1.12, "Disease", weight="bold")
    txt(ax, 0.244, -1.12, "Site", weight="bold")
    txt(ax, 0.499, -1.12, "n / n", ha="center", weight="bold")
    txt(ax, (xb + xe) / 2, -1.12, "Hedges g (95% CI)", ha="center", weight="bold")
    ax.plot([0, 1], [-0.59, -0.59], c="black", lw=0.65)
    ax.plot([pos(0)] * 2, [-0.5, n + len(meta) - 0.4], ls="--", lw=0.75, c="black", zorder=0)
    for j, r in enumerate(t.itertuples()):
        co = BLUE if r.blood else RED
        if j == int(t.blood.sum()):
            ax.plot([0, 0.56], [j - 0.5, j - 0.5], lw=0.6, c="#A8B4BC")
        txt(ax, 0.002, j, r.clinical)
        txt(ax, 0.244, j, r.material)
        txt(ax, 0.499, j, f"{r.n_case}/{r.n_ref}", ha="center")
        delta = 1.96 * np.sqrt(r.var_g)
        ax.plot([pos(r.g - delta), pos(r.g + delta)], [j, j], color=co, lw=1.12)
        ax.scatter(
            [pos(r.g)],
            [j],
            s=17 if len(t) < 12 or r.selected else 14,
            color=co if len(t) < 12 or r.selected else "white",
            edgecolor=co,
            lw=0.93,
            zorder=3,
        )
    ax.plot([0, 1], [n - 0.5, n - 0.5], c="black", lw=0.65)
    for j, (title, z, q) in enumerate(meta):
        y = j + n + 0.12
        txt(ax, 0.002, y, title, weight="bold")
        txt(ax, 0.548, y, q, ha="right")
        ax.fill([pos(z.lo), pos(z.g), pos(z.hi), pos(z.g)], [y, y - 0.31, y, y + 0.31], c=PURPLE)
    yy = n + len(meta) - 0.26
    ax.plot([xb, xe], [yy, yy], c="black", lw=0.65)
    for x in ticks:
        ax.plot([pos(x)] * 2, [yy, yy + 0.18], c="black", lw=0.65)
        txt(ax, pos(x), yy + 0.68, str(x).replace("-", "−"), ha="center")


for k, box, title, t, res, lo, hi, ticks in [
    (
        "A",
        (0, 0, 91, 92),
        "T cell STAT1 activity",
        a,
        [("11 diseases", discovery, "q = 0.0145")],
        -1.5,
        3.5,
        [-1, 0, 1, 2, 3],
    ),
    (
        "B",
        (92, 0, 91, 151),
        "Independent study groups",
        b,
        [
            ("22 studies", validate.loc["source"], "P = 0.019"),
            ("16 diagnoses", validate.loc["validation"], "P = 0.067"),
        ],
        -4.7,
        4.8,
        [-4, -2, 0, 2, 4],
    ),
]:
    ax = p.panel(k, box, title, pad=(1.6, 7, 1.8, 1))
    forest(ax, t, res, lo, hi, ticks)
# Sensitivity via direct subtractions from donor count matrices.
r = pd.read_table(H / "retest_summary.tsv").set_index("analysis")
names = [
    ("Raw", "All T cells"),
    ("No IFN genes", "Omit 30 IFN genes"),
    ("Common no IFN", "164 shared targets"),
    ("No IFN cells", "Omit IFIT1+ naive T cells"),
    ("No cycling cells", "Omit cycling CD8 T cells"),
    ("Neither cell state", "Omit both subsets"),
]
ax = p.panel("C", (0, 92, 91, 59), "Contribution of specific T cell states", pad=(45, 9, 4, 13))
ax.set_ylim(len(names) - 0.4, -0.6)
ax.set_xlim(0.45, 1.13)
ax.set_yticks(np.arange(len(names)), [l for k, l in names])
ax.tick_params(axis="y", length=0)
ax.set_xticks([0.5, 0.7, 0.9, 1.1])
ax.set_xlabel("Pooled Hedges g", size=10)
ax.spines["left"].set_visible(False)
ax.axvline(r.loc["Raw", "g"], lw=0.8, ls="--", color="black")
for j, (k, l) in enumerate(names):
    z = r.loc[k]
    co = PURPLE if j == 0 else TEAL if j < 3 else RED
    ax.plot([z.lo, z.hi], [j, j], color=co, lw=1.3)
    ax.scatter(z.g, j, s=24, c=co, zorder=3)
# Directly measured subtypes from the same disease strata where possible.
col = [
    "SLE",
    "CD",
    "Sepsis",
    "RA",
    "COPD",
    "Periodontitis",
    "SjD",
    "Rhinitis",
    "JDM",
    "AD",
    "MASLD",
]
cls = {
    "T": "All T cells",
    "T.01": "CCR6+ CD4",
    "T.02": "CCR7+ naive",
    "T.03": "LEF1+ naive",
    "T.04": "LTB+ CD4",
    "T.05": "GZMK+ CD8",
    "T.07": "FGFBP2+ CD8",
    "T.08": "TRDC+ T",
    "T.09": "FOXP3+ Treg",
    "T.13": "MAIT-like",
}
ds = d[d.cluster.isin(cls) & d.tf.eq("STAT1")].merge(
    a[["code", "id", "clinical"]], on=["code", "id"]
)
arr = (
    ds.pivot(index="cluster", columns="clinical", values="g")
    .reindex(index=list(cls), columns=col)
    .dropna(axis=1, how="all")
)
ds.to_csv(H / "t_cell_subsets.tsv", sep="\t", index=False)
ax = p.panel("D", (0, 151, 91, 83), "STAT1 activity by T cell subset", pad=(28, 16, 4, 24))
cmap = LinearSegmentedColormap.from_list("reg", [BLUE, "#D5E7F2", "white", "#F6BE95", RED])
cmap.set_bad("#DCDDE2")
arr0 = arr.values
m = ax.pcolormesh(arr0, cmap=cmap, vmin=-1.6, vmax=1.6, edgecolors="white", linewidth=0.48)
ax.set_ylim(len(arr), 0)
ax.set_xticks(
    np.arange(arr.shape[1]) + 0.5, arr.columns, rotation=58, ha="right", rotation_mode="anchor"
)
ax.set_yticks(np.arange(len(cls)) + 0.5, list(cls.values()))
ax.tick_params(axis="both", length=0)
for v in ax.spines.values():
    v.set_visible(False)
cb = p.sub((53, 161, 33, 2.5))
bar = p.fig.colorbar(m, cax=cb, orientation="horizontal", ticks=[-1.5, 0, 1.5])
bar.ax.tick_params(length=0, pad=1)
bar.outline.set_linewidth(0.4)
label = p.sub((29.5, 159, 21, 6))
label.axis("off")
txt(label, 0, 0.44, "Hedges g")
miss = p.sub((2, 159, 23, 6))
miss.axis("off")
miss.set(xlim=(0, 1), ylim=(0, 1))
miss.scatter([0.08], [0.44], s=56, c="#DCDDE2", marker="s")
txt(miss, 0.21, 0.44, "No test")
# Three largest discovery cohorts by effective N.
ax = p.panel("E", (92, 151, 91, 83), "Donor STAT1 activity", pad=(15, 16, 4, 13))
rng = np.random.default_rng(18)
co = ["#276D9F", "#E05F48"]
for j, w in enumerate(a.sort_values("effective_n", ascending=False).head(3).itertuples()):
    with np.load(H / "models" / (w.key + ".npz")) as z:
        s = z["score"][:, list(z["tf"]).index("STAT1")]
        groups = z["case"]
    for k, color in enumerate(co):
        y = s[groups == k]
        x = j + (-0.18 if k == 0 else 0.18)
        ax.scatter(
            x + rng.uniform(-0.132, 0.132, len(y)), y, s=3.3, c=color, edgecolor="none", alpha=0.59
        )
        ax.boxplot(
            [y],
            positions=[x],
            widths=0.225,
            showfliers=False,
            manage_ticks=False,
            medianprops={"color": "black", "lw": 1.15},
            boxprops={"lw": 0.85},
            whiskerprops={"lw": 0.8},
            capprops={"lw": 0.8},
        )
    top = s.max() + 0.7
    ax.plot(
        [j - 0.2, j - 0.2, j + 0.2, j + 0.2], [top, top + 0.38, top + 0.38, top], c="black", lw=0.7
    )
    txt(ax, j, top + 1.35, "q = " + (f"{w.q:.1e}" if w.q < 0.001 else f"{w.q:.2f}"), ha="center")
ax.set_xticks([0, 1, 2], ["SLE", "CD", "RA"])
ax.set_xlim(-0.55, 2.55)
ax.set_ylim(-6, 14.1)
ax.set_ylabel("Regulon score", size=10)
ax.legend(
    handles=[
        Line2D([], [], marker="o", linestyle="", color=c, label=l, markersize=5)
        for c, l in zip(co, ["Study control", "Disease"])
    ],
    loc="lower center",
    bbox_to_anchor=(0.49, 1.005),
    ncol=2,
    columnspacing=0.8,
    handlelength=0.8,
)
p.save()
issues, docs, images = qa_pdf.audit("STAT1", H)
(H / "STAT1" / "checks.json").write_text(json.dumps(dict(issues=issues, docs=docs), indent=2))
print(issues[:15])
