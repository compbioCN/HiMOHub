import os
from components import *
import matplotlib as mpl
from matplotlib import pyplot as plt, font_manager, colors
import fitz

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
    }
)


def read(f):
    return pd.read_table(D / (f + ".tsv"))


W, H = 182, 218
fig = plt.figure(figsize=(W / 25.4, H / 25.4))


def ax(x, t, w, h):
    return fig.add_axes([x / W, 1 - (t + h) / H, w / W, h / H])


def text(x, y, s, size=9, b=False, **kw):
    fig.text(
        x / W,
        1 - y / H,
        s,
        ha="center",
        va="center",
        size=size,
        weight="bold" if b else "normal",
        **kw,
    )


def tag(x, y, s):
    text(x, y, s, 14, True)


def qfmt(q):
    return "<0.001" if q < 0.001 else f"{q:.3f}"


blue = "#276D9F"
red = "#E05F48"
teal = "#60A897"
purple = "#726BAE"
sites = ["Skin", "Lung", "Salivary gland", "Synovium", "Brain", "Intestine", "Duodenum"]
short = ["Skin", "Lung", "Gland", "Synovium", "Brain", "Crohn", "Celiac"]
base = pd.concat([read("Tissue"), read("External")])
rec = read("Replication")
subbase = pd.concat([read("Components_main"), read("Components_external")])
tag(3, 4, "A")
text(44, 4, "Spatial clustering", 10, True)
q = rec.query("model=='Adjusted' and kind=='Within'").sort_values("q2").set_index("a")
a = ax(37, 11, 38, 63)
mat = (
    base.query("model=='Adjusted' and kind=='Within'")
    .pivot(index="a", columns="tissue", values="mean")
    .loc[q.index, sites]
)
cm = colors.LinearSegmentedColormap.from_list("mat", ["#ffffff", "#8AB6D6", blue])
pc = a.pcolormesh(np.array(mat), cmap=cm, vmin=0, vmax=0.25, edgecolors="white", linewidth=0.55)
a.invert_yaxis()
a.set_yticks(np.arange(15) + 0.5, q.index)
a.set_xticks(np.arange(7) + 0.5, short, rotation=50, ha="right", rotation_mode="anchor")
a.tick_params(length=0, pad=2)
a.axvline(5, c="black", lw=0.85)
a.spines[["left", "bottom"]].set_visible(False)
for i, j in zip(*np.where(mat.isna())):
    a.text(j + 0.5, i + 0.5, "×", ha="center", va="center")
text(82.8, 8.7, "q", 9, True)
for j, x in enumerate(q.q2):
    text(82.8, 13.1 + j * 4.2, qfmt(x), 9, x < 0.05)
text(11, 84, "Δr", 10)
fig.colorbar(
    pc, cax=ax(18, 82.5, 24, 2.6), orientation="horizontal", ticks=[0, 0.125, 0.25], format="%g"
).ax.tick_params(length=2, pad=1)


def forest(a, t, lim, ticks, shade=True, highlight=5, shadeend=7):
    n = len(t)
    a.set_ylim(n - 0.5, -0.5)
    a.set_xlim(*lim)
    a.set_xticks(ticks)
    a.axvline(0, c="black", ls=":", lw=0.7)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0, pad=2)
    if shade:
        a.axhspan(highlight - 0.5, shadeend - 0.5, color="#eff6fa", lw=0)
    for i, row in enumerate(t.itertuples()):
        color = teal if row.mean >= 0 else purple
        if shade:
            color = blue if i < highlight else red
        a.plot([row.lo, row.hi], [i, i], color=color, lw=1.3)
        a.plot(row.mean, i, "o", color=color, ms=4.3)
    a.set_yticks(range(n), t.index)


tag(94, 4, "B")
text(140, 4, "Complement / ECM and fibroblasts", 10, True)
s = (
    base.query("model=='Adjusted' and a=='Complement / ECM' and b=='Fibroblast'")
    .set_index("tissue")
    .loc[sites]
)
s.index = [f"{k} ({n})" for k, n in zip(short, s.n)]
b = ax(122, 11, 45, 25)
forest(b, s, (-0.01, 0.185), [0, 0.08, 0.16])
text(175, 9, "P", 9, True)
for j, p in enumerate(s.p):
    text(175, 11 + (j + 0.5) * 25 / 7, qfmt(p))
text(144, 45, "Near − distant r", 10)
tag(94, 51, "C")
text(140, 51, "Matrix and C1Q near fibroblasts", 10, True)
m = subbase.query("a=='Matrix minus C1Q' and b=='Fibroblast'").set_index("tissue").loc[sites]
m.index = short
c = ax(122, 57, 45, 25)
forest(c, m, (-0.045, 0.072), [-0.04, 0, 0.04])
text(175, 55, "q", 9, True)
for j, p in enumerate(m.q):
    text(175, 57 + (j + 0.5) * 25 / 7, qfmt(p))
text(144, 91, "Δr (matrix) − Δr (C1Q)", 10)
# The largest Crohn section was selected by number of spots alone.
u = read("local/sections").query("src=='Intestine'").nlargest(1, "spots").iloc[0]
row = get_meta().query("key==@u.key").iloc[0]
xy, dep, rich, z = get_x(row)
ctrl = np.column_stack([z[list(g)].mean(axis=1) for g in markers.values()])
tech = np.c_[np.ones(len(dep)), np.log(dep), np.log(rich)]
full = np.c_[tech, ctrl]
X = np.column_stack([z[list(sub[k])].mean(1) for k in ("Matrix", "C1Q")])
R = X - full @ np.linalg.pinv(full) @ X
f = ctrl[:, 2] - tech @ np.linalg.pinv(tech) @ ctrl[:, 2]
e = cKDTree(xy).query_pairs(1.01, output_type="ndarray")
ns = np.bincount(e.ravel(), weights=f[e[:, ::-1]].ravel(), minlength=len(dep))
w = np.bincount(e.ravel(), minlength=len(dep))
nbr = ns / np.maximum(1, w)
nbr[w == 0] = np.nan
x = np.c_[nbr, R]
x = (x - np.nanmean(x, axis=0)) / np.nanstd(x, axis=0)
mapped = pd.DataFrame(np.c_[xy, x], columns=["x", "y", "Fibroblast_neighbors", "Matrix", "C1Q"])
mapped["section"] = u.key
export(mapped, "Illustration")
cmap = colors.LinearSegmentedColormap.from_list("map", [blue, "#edeff2", red])
for i, name in enumerate(["Nearby fibroblast markers", "Matrix", "C1Q"]):
    tag(3 + 60 * i, 99, "DEF"[i])
    text(31 + 60 * i, 99, name, 10, True)
    g = ax(4 + i * 60, 103, 54, 47)
    g.set_aspect("equal")
    g.axis("off")
    sc = g.scatter(
        xy[:, 0], -xy[:, 1], s=5.3, c=x[:, i], cmap=cmap, vmin=-2, vmax=2, linewidth=0, marker="h"
    )
    g.margins(0.015)
fig.colorbar(
    sc, cax=ax(67, 152, 48, 2.2), orientation="horizontal", ticks=[-2, -1, 0, 1, 2]
).ax.tick_params(length=1.5, pad=1)
text(49, 153, "Spot z score")
tag(3, 163, "G")
text(89, 163, "Changes in spatial association in paired skin biopsies", 10, True)
skin = read("Skin").query("model=='Adjusted' and kind=='Between' and q<.05").sort_values("mean")
skin.index = [k.a + "  ×  " + k.b for k in skin.itertuples()]
g = ax(72, 169, 91, 35)
forest(g, skin, (-0.071, 0.046), [-0.06, -0.03, 0, 0.03], False)
text(174, 167, "q", 9, True)
for j, p in enumerate(skin.q):
    text(174, 169 + (j + 0.5) * 35 / len(skin), qfmt(p))
text(117, 214, "Lesional − nonlesional Δr", 10)
fp = D / "Spatial_neighborhoods.pdf"
for axis in fig.axes:
    for obj in axis.collections:
        obj.set_rasterized(False)
fig.savefig(fp)
doc = fitz.open(fp)
fonts = [s[3] for s in doc[0].get_fonts()]
print(fonts)
assert (
    all("Arial" in k for k in fonts) and any("Bold" in k for k in fonts) and not doc[0].get_images()
)
doc[0].get_pixmap(matrix=fitz.Matrix(1.85, 1.85)).save(str(P / "preview.png"))
# Independent supplementary panel connecting the two genes shared with the cell-source analysis.
W, H = 182, 106
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
link = pd.concat([read("Link_Sites"), read("Link_External")])
for i, (data, key, name, lim, ticks) in enumerate(
    [
        (subbase, "C1Q", "C1QA, C1QB and C1QC", (-0.019, 0.122), [0, 0.05, 0.1]),
        (link, "C1QB and C1QC", "C1QB and C1QC", (-0.019, 0.122), [0, 0.05, 0.1]),
        (link, "IL1R2 panel", "IL1R2-associated response", (-0.03, 0.11), [0, 0.05, 0.1]),
        (
            link,
            "Full minus reduced",
            "Effect of including C1QB and C1QC",
            (-0.015, 0.045),
            [-0.01, 0.01, 0.03],
        ),
    ]
):
    x, y = 91 * (i % 2), 53 * (i // 2)
    tag(x + 3, y + 4, "ABCD"[i])
    text(x + 47, y + 4, name, 10, True)
    d = data[(data.a == key) & (data.b == "Fibroblast")].set_index("tissue").loc[sites]
    d.index = [f"{k} ({n})" for k, n in zip(short, d.n)]
    a = ax(x + 29, y + 12, 46, 26)
    forest(a, d, lim, ticks)
    text(x + 83, y + 9, "q", 9, True)
    for j, p in enumerate(d.q):
        text(x + 83, y + 12 + (j + 0.5) * 26 / 7, qfmt(p))
    text(x + 52, y + 48, "Δr with fibroblast markers" if i != 3 else "Δr (full) − Δr (reduced)", 10)
fp = D / "C1Q_IL1R2.pdf"
fig.savefig(fp)
doc = fitz.open(fp)
fonts = [s[3] for s in doc[0].get_fonts()]
assert (
    all("Arial" in k for k in fonts) and any("Bold" in k for k in fonts) and not doc[0].get_images()
)
doc[0].get_pixmap(matrix=fitz.Matrix(1.85, 1.85)).save(str(P / "link.png"))
