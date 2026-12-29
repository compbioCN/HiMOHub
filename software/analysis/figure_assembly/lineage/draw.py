from pathlib import Path
import fitz, pandas as pd, numpy as np, json, os
from matplotlib.colors import to_rgb, LinearSegmentedColormap
from scipy.stats import binomtest, ttest_1samp

O = Path(__file__).resolve().parent
R = O.parents[1]
L = R / "Additional_checks/lineage_audit"


def load(k):
    return pd.read_table((O if k in ("inflammation_six", "rank_transfer") else L) / (k + ".tsv"))


def read(i):
    return pd.read_table(R / "clinical_and_agent_studies/biology29/public" / ("Inflammation29_" + i + ".tsv"))


def do_order(df):
    return (
        df.assign(tissue_order=df.region.map(tissue_order))
        .sort_values(["tissue_order", "source"])
        .drop(columns="tissue_order")
    )


reg = {
    "Blood": ("Blood", "#E05F48"),
    "Gut": ("Gut", "#60A897"),
    "Respiratory": ("Airways/lung", "#276D9F"),
    "Skin": ("Skin", "#F5BC6E"),
    "Endometrium": ("Endometrium", "#C7AED5"),
    "Synovium or synovial fluid": ("Synovial", "#726BAE"),
    "Carotid artery": ("Carotid artery", "#EA945A"),
    "Cerebrospinal fluid": ("CSF", "#78C4D4"),
    "Gingiva": ("Gingiva", "#86A667"),
    "Labial gland": ("Labial gland", "#E5948E"),
}
tissue_order = {k: i for i, k in enumerate(reg)}
raw = load("transfer_all_sources")
allp = raw.query('analysis=="All eligible"')
catalog = pd.read_table(R / "cellular_landscape/landscape/catalog.tsv").set_index("signature")
abbrev = catalog.short.to_dict()
abbrev.update(
    PF013="LINC02791",
    PF018="LINC01363",
    PF001="Immediate early",
    PF004="Interferon",
    PF011="S100",
    PF016="IL1R2",
    PF036="CHI3L2",
)
cols = allp[["fold", "region", "source", "project", "tissue", "block"]].drop_duplicates()
cols = pd.concat([do_order(cols[cols.fold == t]) for t in ["Discovery", "Held out"]])
matrix = allp.pivot(index="family", columns="source", values="M_share")[cols.source]
matrix = matrix.loc[matrix.iloc[:, :31].mean(1).sort_values().index]
assert matrix.shape == (82, 44)
six = load("inflammation_six")
study = load("rank_transfer")
bp = do_order(
    study.query("exclusions!='Anatomy'")
    .pivot(index=["region", "source"], columns="analysis", values="rho")
    .reset_index()
)
cp = load("case_control")
cp = do_order(
    cp.pivot(index=["region", "source"], columns="reference_class", values="triplet")
    .dropna()
    .reset_index()
)
sources = load("source")
assert len(cp) == 11 and len(bp) == 13
fdir = Path(os.environ["ARIAL_DIR"])
fonts = {
    i: fitz.Font(fontfile=str(fdir / ("ARIAL" + s + ".TTF")))
    for i, s in [("r", ""), ("b", "BD"), ("i", "I")]
}
assert (
    fonts["b"].is_bold and not fonts["r"].is_bold and all("Arial" in f.name for f in fonts.values())
)
W = 183 * 72 / 25.4
H = 248 * 72 / 25.4
document = fitz.open()
p = document.new_page(width=W, height=H)
tw = fitz.TextWriter(p.rect)


def text(x, y, s, size=9, face="r", ha="l"):
    ft = fonts[face]
    dx = ft.text_length(s, fontsize=size)
    if ha == "c":
        x -= dx / 2
    if ha == "r":
        x -= dx
    assert x > -0.1 and x + dx < W + 0.05, (x, y, s, dx)
    tw.append((x, y), s, font=ft, fontsize=size)
    return dx


def center(x, y, s, sz=9, b=False):
    return text(x, y, s, sz, "b" if b else "r", "c")


def right(x, y, s, b=False):
    return text(x, y, s, 9, "b" if b else "r", "r")


def col(v):
    return to_rgb(v)


def line(x1, y1, x2, y2, k="#121212", w=0.6, dash=None):
    p.draw_line((x1, y1), (x2, y2), color=col(k), width=w, dashes=dash)


sh = p.new_shape()


def rect(x, y, w, h, k):
    sh.draw_rect(fitz.Rect(x, y, x + w, y + h))
    sh.finish(fill=col(k), color=None, width=0)


def dot(x, y, k, r=2.3, fmt="o", ec="white", lw=0.35):
    if fmt == "o":
        p.draw_circle((x, y), r, color=col(ec), fill=col(k), width=lw)
    else:
        pts = [(x, y - r * 1.2), (x - r * 1.04, y + r * 0.82), (x + r * 1.04, y + r * 0.82)]
        p.draw_polyline(pts, fill=col(k), color=col(ec), width=lw, closePath=True)


def legend(x, y, s, c, fmt="o"):
    dot(x + 3, y - 3, c, 2.8, fmt)
    return text(x + 9, y, s) + x + 14


def label(x, y, s):
    text(x + 1, y + 13, s, 14, "b")


def axis(x, y, w, m, M, ticks, txt, fmt=lambda t: str(t), grid=None):
    f = lambda a: x + w * (a - m) / (M - m)
    line(x, y, x + w, y)
    for j in ticks:
        if grid:
            line(f(j), grid, f(j), y - 0.4, "#DBE2E8", 0.42)
        line(f(j), y, f(j), y + 2.5)
        center(f(j), y + 11, fmt(j))
    center(x + w / 2, y + 23, txt, 10)
    return f


blue = "#276D9F"
orange = "#EA945A"
violet = "#726BAE"
red = "#E05F48"
green = "#60A897"
pale = "#DDE3E7"
dk = "#425765"
# panel A
label(0, 0, "A")
cm = LinearSegmentedColormap.from_list(
    "MT", ["#624B9B", "#A98DC6", "#FEFDF4", "#64B8C6", "#145A90"], N=220
)


def gradient(t):
    return tuple(cm(float(t)))[:3]


text(23, 12, "Monocyte/macrophage share of the two lineage scores", 9.2, "b")
for i in range(180):
    rect(296 + i * 0.68, 4, 0.73, 8, gradient((i + 0.5) / 180))
for i in [0, 25, 50, 75, 100]:
    center(296 + i * 1.224, 22, str(i) + ("%" if i == 100 else ""))
rect(440, 4, 8, 8, pale)
text(451, 12, "Unavailable")
xpos = 8
for key, (nm, k) in reg.items():
    rect(xpos, 26, 7.5, 7.5, k)
    xpos += 10 + text(xpos + 10, 33, nm) + 6.1
print("key end", xpos)


def pos(x, j):
    return x + 3.67 * j + (3 if j >= 31 else 0)


ya = 56
dy = 9.56
for side, x in enumerate([91, 353]):
    for start, n, txt in [(0, 31, "Discovery"), (31, 13, "Held out")]:
        center(pos(x, start) + 3.67 * n / 2, 45, txt, 9, True)
    prev = None
    for j, rr in enumerate(cols.itertuples()):
        x0 = pos(x, j)
        rect(x0, 48, 3.7, 6, reg[rr.region][1])
        if prev != rr.region and j > 0 and j != 31:
            line(x0, 47.7, x0, 54, "white", 0.7)
        prev = rr.region
    m = matrix.iloc[side * 41 : side * 41 + 41]
    for i, (family, row) in enumerate(m.iterrows()):
        y = ya + i * dy
        bold = family in set(six.family)
        right(x - 3.6, y + dy * 0.81, abbrev[family], bold)
        for j, v in enumerate(row):
            rect(pos(x, j), y, 3.72, dy + 0.03, pale if np.isnan(v) else gradient(v))
    for j in [0, 31]:
        xx = pos(x, j)
        n = 31 if j == 0 else 13
        for r in range(1, 41):
            line(xx, ya + r * dy, xx + n * 3.67, ya + r * dy, "white", 0.32)
        for r in range(j + 1, j + n):
            if cols.region.iloc[r] != cols.region.iloc[r - 1]:
                line(pos(x, r), ya, pos(x, r), ya + 41 * dy, "white", 0.68)
print("matrix end", ya + 41 * dy)
# Panel B
y0 = 453
label(0, y0, "B")
legend(21, y0 + 12, "All eligible", blue)
legend(85, y0 + 12, "Disjoint subset", orange, "^")
text(160, y0 + 12, "Both q = 0.00024")
yaxis = y0 + 98
fx = axis(
    78,
    yaxis,
    160,
    0.5,
    1,
    [0.5, 0.6, 0.7, 0.8, 0.9, 1],
    "Rank correlation (ρ)",
    lambda v: f"{v:.1f}",
    y0 + 17,
)


def tracks(rows, x, y, ystep):
    last = ""
    for i, r in enumerate(rows.itertuples()):
        yy = y + i * ystep
        if r.region != last:
            n = (rows.region == r.region).sum()
            if i:
                line(x, yy - ystep * 0.65, x + 165, yy - ystep * 0.65, "#CAD6DC", 0.33)
            bar = ystep * n - 1.4
            rect(x - 5, yy - ystep * 0.5, 3, bar, reg[r.region][1])
            right(x - 8, yy + (n - 1) * ystep / 2 + 3, reg[r.region][0])
        last = r.region
        yield r, yy


# Vary track spacing to give singleton tissues a full text line
def rows(z, xx, ww, y, h):
    groups = list(z.groupby("region", sort=False))
    sp = (h - 10.7 * len(groups)) / (len(z) - len(groups))
    for i, (k, t) in enumerate(groups):
        dy = 10.7 + (len(t) - 1) * sp
        if i:
            line(xx, y, xx + ww, y, "#CAD6DC", 0.32)
        right(xx - 8, y + dy / 2 + 3.25, reg[k][0])
        rect(xx - 5, y + 0.65, 3, dy - 1.3, reg[k][1])
        for j, (_, r) in enumerate(t.iterrows()):
            yield r, y + dy / 2 + (j - (len(t) - 1) / 2) * (dy / len(t))
        y += dy


for r, yy in rows(bp, 78, 160, y0 + 16, 81):
    a, b = fx(r["All eligible"]), fx(r["Disjoint, excluding S100 and IFN"])
    line(a, yy, b, yy, "#7891A1", 0.8)
    dot(b, yy, orange, 2.35, "^")
    dot(a, yy, blue, 2.0)
# Panel C
label(258, y0, "C")
legend(312, y0 + 12, "Discovery", blue)
legend(397, y0 + 12, "Held out", orange, "^")
fx = axis(
    353,
    yaxis,
    151,
    0.45,
    0.85,
    [0.5, 0.6, 0.7, 0.8],
    "Monocyte/macrophage share",
    lambda v: str(round(v * 100)) + "%",
    y0 + 17,
)
line(fx(0.5), y0 + 16, fx(0.5), yaxis, dk, 0.5, "[2 2]")
for i, f in enumerate(six.family.unique()):
    yy = y0 + 23 + i * 13.5
    right(346, yy + 3, abbrev[f])
    for lab, color, step, shape in [("Discovery", blue, -2.5, "o"), ("Held out", orange, 2.5, "^")]:
        r = six.query("family==@f and fold==@lab").iloc[0]
        line(fx(r.L), yy + step, fx(r.H), yy + step, color, 1.4)
        dot(fx(r["mean"]), yy + step, color, 2.65, shape)
# Panel D
y0 = 579
label(0, y0, "D")
legend(25, y0 + 12, "Discovery", blue)
legend(91, y0 + 12, "Held out", orange, "^")
text(164, y0 + 12, "Both q < 0.001")
yaxis = y0 + 97
xx = 36
ww = 208
fy = lambda v: yaxis - 78 * (v - 0.20) / 0.65
for tick in [0.2, 0.4, 0.6, 0.8]:
    yy = fy(tick)
    right(xx - 5, yy + 3, str(round(100 * tick)) + "%")
    line(xx - 3, yy, xx + ww, yy, pale, 0.42)
line(xx, fy(0.85), xx, yaxis)
fx = axis(
    xx,
    yaxis,
    ww,
    0.2,
    0.85,
    [0.2, 0.4, 0.6, 0.8],
    "IFN score share",
    lambda t: str(round(t * 100)) + "%",
)
line(fx(0.2), fy(0.2), fx(0.85), fy(0.85), dk, 0.7, "[2 2]")
for r in sources.itertuples():
    dot(
        fx(r.IFN),
        fy(r.S100),
        blue if r.fold == "Discovery" else orange,
        2.5,
        "o" if r.fold == "Discovery" else "^",
    )
text(10, y0 + 64, "S100", 9, "b") if False else None
# Panel E
label(258, y0, "E")
legend(285, y0 + 12, "Controls", green)
legend(348, y0 + 12, "Cases", red, "^")
# The final figure assembly revision displays the adjusted value for this contrast.
text(414, y0 + 12, "q = 0.241")
fx = axis(339, yaxis, 167, 0, 30, [0, 10, 20, 30], "S100 − IFN (percentage points)", grid=y0 + 17)
for r, yy in rows(cp, 339, 167, y0 + 16, 80):
    a, b = fx(r["case"]), fx(r["control"])
    line(a, yy, b, yy, "#657A89", 0.9)
    dot(b, yy, green, 2.4)
    dot(a, yy, red, 2.6, "^")
sh.commit(overlay=False)
tw.write_text(p, color=(0, 0, 0))
w = fitz.TextWriter(p.rect)
t = "S100 score share"
w.append(
    (10, y0 + 58 + fonts["r"].text_length(t, fontsize=10) / 2), t, font=fonts["r"], fontsize=10
)
w.write_text(
    p,
    morph=(fitz.Point(10, y0 + 58 + fonts["r"].text_length(t, fontsize=10) / 2), fitz.Matrix(90)),
    color=(0, 0, 0),
)
print("width", W, H)
document.save(O / "Figure.pdf", garbage=4, deflate=True)
d = fitz.open(O / "Figure.pdf")
pp = d[0]
pp.get_pixmap(matrix=fitz.Matrix(2, 2)).save(O / "Preview.png")
print(pp.get_fonts())
assert all("Arial" in f[3] for f in pp.get_fonts())
for r in pp.get_text("words"):
    if r[0] < 0 or r[1] < 0 or r[2] > W or r[3] > H:
        print("overflow", r)
(O / "panels").mkdir(exist_ok=True)
for k, (x0, y0, x1, y1) in zip(
    "ABCDE",
    [(0, 0, W, 452), (0, 452, 252, 578), (257, 452, W, 578), (0, 578, 252, H), (257, 578, W, H)],
):
    doc = fitz.open()
    page = doc.new_page(width=x1 - x0, height=y1 - y0)
    page.show_pdf_page(page.rect, d, 0, clip=fitz.Rect(x0, y0, x1, y1))
    doc.save(O / f"panels/{k}.pdf", garbage=4, deflate=True)
