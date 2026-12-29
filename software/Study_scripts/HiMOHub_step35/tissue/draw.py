"""Assemble the cross-tissue comparison. Set ARIAL_DIR if required."""

from geometry import *
import fitz, os, json
from matplotlib.colors import to_rgb, LinearSegmentedColormap as Map

D = Path(os.environ["ARIAL_DIR"])
ft = [fitz.Font(fontfile=str(D / k)) for k in ["ARIAL.TTF", "ARIALBD.TTF"]]
W, H = 518.74, 699
doc = fitz.open()
p = doc.new_page(width=W, height=H)
sh = p.new_shape()
tw = fitz.TextWriter(p.rect)


def text(x, y, s, sz=9, b=0, align=0):
    f = ft[b]
    w = f.text_length(s, sz)
    x -= w * align / 2
    assert x >= -0.2 and x + w < W + 0.1, (x, s, w)
    tw.append((x, y), s, font=f, fontsize=sz)


def center(x, y, s, sz=9, b=0):
    text(x, y, s, sz, b, 1)


def right(x, y, s, sz=9, b=0):
    text(x, y, s, sz, b, 2)


def tag(x, y, ch, label):
    text(x + 2, y + 13, ch, 14, 1)
    text(x + 19, y + 12, label, 10, 1)


def box(x, y, w, h, c):
    sh.draw_rect(fitz.Rect(x, y, x + w, y + h))
    sh.finish(fill=to_rgb(c), color=None, width=0)


def line(x, y, u, v, c="black", w=0.6):
    sh.draw_line((x, y), (u, v))
    sh.finish(color=to_rgb(c), width=w)


def dot(x, y, c, r=2.3, edge="white"):
    sh.draw_circle((x, y), r)
    sh.finish(fill=to_rgb(c), color=to_rgb(edge), width=0.37)


def bar(x, y, w, c):
    for j in range(96):
        box(x + w * j / 96, y, w / 96 + 0.1, 6, c(j / 95))


def cm(name, colors):
    z = Map.from_list(name, colors, N=256)
    return lambda i: tuple(z(float(i)))[:3]


def val(q):
    return "<0.001" if q < 0.001 else "%.3f" % q


oCols = ["#60A897", "#276D9F", "#F5BC6E"]
ep = "#E05F48"
tc = "#726BAE"
alt = "#276D9F"
ink = "#212931"
grid = "#D6DDE3"
corr = cm("corr", ["#F8F1DA", "#F5BC6E", "#E68561", "#B35462", "#743F69", "#392959"])
pairs = pd.read_table(O / "pairs.tsv")
est = pd.read_table(O / "estimates.tsv")
parts = ["Matched", "Additional"]
for k, part in enumerate(parts):
    s = k * 262
    tag(s, 0, "AB"[k], ["Donor-matched sources (26)", "Additional sources (33)"][k])
    t = a[a.panel == part].drop_duplicates("source").sort_values(["tissue", "source"])
    n = len(t)
    idx = dict(zip(t.source, range(n)))
    x = s + 49
    y = 35
    h = 164
    d = h / n
    u = pairs[(pairs.panel == part) & pairs.set.eq("Dictionary")]

    def heat(i, j, v):
        box(x + j * d, y + i * d, d + 0.05, d + 0.05, corr((v - 0.15) / 0.85))

    for z in u.itertuples():
        i = idx[z.first]
        j = idx[z.second]
        assert i < j
        heat(i, j, z.E)
        heat(j, i, z.T)
    v = 0
    for col, g in zip(oCols, organs):
        n0 = (t.tissue == g).sum()
        w = n0 * d
        box(x + v, y - 5, w, 4, col)
        box(x - 5, y + v, 4, w, col)
        center(x + v + w / 2, y - 8, g + " (" + str(n0) + ")")
        right(x - 8, y + v + w / 2 + 3, g)
        v += w
        if g != organs[-1]:
            line(x + v, y, x + v, y + h, "white", 1)
            line(x, y + v, x + h, y + v, "white", 1)
line(38, 209, 46, 209, ep, 2.8)
text(50, 212, "Upper triangle   Epithelium vs myeloid")
line(38, 220, 46, 220, tc, 2.8)
text(50, 223, "Lower triangle   T cells vs myeloid")
text(286, 215, "Spearman ρ", 10)
bar(355, 205, 130, corr)
for v in [0.2, 0.4, 0.6, 0.8, 1]:
    center(355 + 130 * (v - 0.15) / 0.85, 223, "%g" % v)
tag(0, 228, "C", "Concordance of program rankings")
tag(260, 228, "D", "Difference in concordance by program set")


def xaxis(x, y, w, lo, hi, ticks, title, ht):
    f = lambda t: x + w * (t - lo) / (hi - lo)
    for a0 in ticks:
        u = f(a0)
        line(u, y, u, y - ht, "#9BA9AE" if a0 == 0 else grid, 0.6 if a0 == 0 else 0.4)
        line(u, y, u, y + 2)
        center(u, y + 11, "%g" % a0)
    line(x, y, x + w, y)
    center(x + w / 2, y + 22, title, 10)
    return f


def ci(f, e, y, col, sgn=1):
    line(f(sgn * e.lo), y, f(sgn * e.hi), y, col, 1.5)
    dot(f(sgn * e.estimate), y, col, 3)


fc = xaxis(87, 318, 157, 0.36, 0.98, [0.4, 0.5, 0.6, 0.7, 0.8, 0.9], "Mean Spearman ρ", 58)
fd = xaxis(345, 318, 121, -0.04, 0.33, [0, 0.1, 0.2, 0.3], "Epithelial minus T cell Δρ", 58)
for x, fc0, t in [(62, True, "Same tissue"), (146, False, "Across tissues")]:
    dot(x, 251, "black" if fc0 else "white", 2.8, "black")
    text(x + 7, 254, t)
for k, (color, st) in enumerate(zip([ink, alt], parts)):
    x = 303 + 73 * k
    dot(x, 251, color, 3.1)
    text(x + 6, 254, st)
center(494, 254, "q", 9, 1)
for i0, st in enumerate(parts):
    z = est[est.panel.eq(st) & est.set.eq("Dictionary")].set_index("measure")
    for j, (g, clr) in enumerate(zip("ET", [ep, tc])):
        y = 265 + 29 * i0 + j * 14
        right(82, y + 3, ["Epithelium", "T cells"][j])
        xx = []
        for nm in ("Across", "Within"):
            e = z.loc[nm + " " + g]
            lo, hi, u = map(fc, [e.lo, e.hi, e.estimate])
            xx.append(u)
            line(lo, y, hi, y, clr, 1.55)
        line(xx[0], y, xx[1], y, clr, 0.5)
        dot(xx[0], y, "white", 3.1, clr)
        dot(xx[1], y, clr, 3.2)
    text(2, 275 + 29 * i0, ["n = 26", "n = 33"][i0], 9, 1)
line(0, 286, 247, 286, grid, 0.5)
for i0, (g, title) in enumerate(
    zip(["Dictionary", "Coordination", "Bulk"], ["All programs", "Coordinated", "Bulk recurrent"])
):
    y = 263 + i0 * 20
    right(339, y + 7, title)
    for j, st in enumerate(parts):
        e = est[(est.panel == st) & (est.set == g) & (est.measure == "E minus T")].iloc[0]
        y0 = y + 9 * j
        color = [ink, alt][j]
        ci(fd, e, y0, color)
        center(494, y0 + 3, val(e.q))
tag(0, 346, "E", "Rank concordance within each lineage")
tag(260, 346, "F", "Myeloid and T cell rankings")
dr = pd.read_table(O / "direct_lineage.tsv").rename(columns={"drop": "estimate"})
fe = xaxis(83, 421, 161, 0, 0.35, [0, 0.1, 0.2, 0.3], "Within minus across tissues (Δρ)", 57)
ff = xaxis(345, 421, 121, -0.26, 0.18, [-0.2, -0.1, 0, 0.1], "Myeloid minus T cell Δρ", 57)
rs = pd.read_table(O / "rankchecks.tsv").rename(columns={"drop": "estimate"})
for i0, g in enumerate("ETM"):
    y = 367 + i0 * 20
    right(78, y + 7, ["Epithelium", "T cells", "Mono/mac"][i0])
    right(339, y + 7, ["All programs", "Coordinated", "Bulk recurrent"][i0])
    for j, st in enumerate(parts):
        e = dr[(dr.panel == st) & (dr.measure == g)].iloc[0]
        y0 = y + 9 * j
        color = [ink, alt][j]
        ci(fe, e, y0, color)
        if i0 == 0:
            e = dr[(dr.panel == st) & (dr.measure == "M-T")].iloc[0]
            qval = e.q_contrast6
        else:
            e = rs[
                (rs.panel == st) & (rs.measure == "M-T") & (rs.programs == [0, 15, 11][i0])
            ].iloc[0]
            qval = e.q_contrast18
        ci(ff, e, y0, color)
        center(494, y0 + 3, val(qval))
center(494, 358, "q", 9, 1)
tag(0, 451, "G", "Coordinated programs across tissues")
grad = cm("w", ["#3169A1", "#86BCCE", "#F9F8F1", "#EA9A6B", "#B9332F"])
sel = pd.read_table(O / "programs.tsv").query("coordinated").short
sel0 = a[a.program.isin(sel)].groupby(["program", "panel", "tissue"])[["E", "T"]].mean()
sel = sel0.E.unstack([1, 2]).mean(axis=1).sort_values(ascending=False).index
short = {
    "Complement / ECM": "Complement / ECM",
    "HLA-DQA2 / FIBCD1": "HLA-DQA2 / FIBCD1",
    "Interferon response": "IFN response",
}
for j, g in enumerate(["E", "T"]):
    x = 103 + j * 94
    center(x + 43, 483, ["Epithelial weight", "T cell weight"][j], 9, 1)
    for k, o in enumerate(organs):
        center(x + 15 + 30 * k, 497, o)
        box(x + 30 * k, 500, 28, 2.7, oCols[k])
        for i, pr in enumerate(sel):
            if j == k == 0:
                right(x - 4, 514.2 + i * 11.2, short.get(pr, pr))
            for z, st in enumerate(parts):
                v = sel0.loc[(pr, st, o), g]
                box(x + 30 * k + 14 * z, 505 + i * 11.2, 13.6, 10.8, grad(v))
box(4, 682, 5, 8, ink)
box(10, 682, 5, 8, alt)
text(19, 690, "Matched | Additional")
bar(120, 679, 155, grad)
for v in [0, 0.25, 0.5, 0.75, 1]:
    center(120 + v * 155, 696, "%g" % v)
co = pd.read_table(O / "contrasts.tsv")
for ii, pr in enumerate(["OSM / HBEGF", "Complement / ECM", "S100 response"]):
    start = 454 + ii * 79
    tag(301, start, "HIJ"[ii], pr)
    rows = co[
        (co.program == pr) & co.score.eq("E") & co.tissue1.eq("Gut") & co.tissue2.eq("Skin")
    ].set_index("panel")
    for j, st in enumerate(parts):
        v = a[(a.program == pr) & (a.panel == st)]
        clr = [ink, alt][j]
        x = 342 + j * 100
        center(x + 32, start + 25, "q = " + val(rows.loc[st, "q"]))
        for l0, g in enumerate(["Gut", "Skin"]):
            y = start + 36 + l0 * 12
            z = v[v.tissue == g].E.to_numpy()
            if j == 0:
                right(x - 4, y + 3, g)
            xy = x + np.sort(z) * 111.66667
            line(x, y, x + 67, y, grid, 0.35)
            for n0, t in enumerate(xy):
                dot(t, y + (n0 % 3 - 1) * 2.2, oCols[0 if l0 == 0 else 2], 2.1)
            line(x + z.mean() * 111.66667, y - 4.7, x + z.mean() * 111.66667, y + 4.7, clr, 1.6)
        y = start + 57
        line(x, y, x + 67, y)
        for tick in [0, 0.3, 0.6]:
            center(x + 111.66667 * tick, y + 10, "%g" % tick)
    if ii == 0:
        center(375, 453, "Matched", 9, 1)
        center(475, 453, "Additional", 9, 1)
    if ii == 2:
        center(421, 695, "Epithelial weight", 10)
sh.commit()
tw.write_text(p, color=(0, 0, 0))
doc.save(O / "Figure.pdf", garbage=4, deflate=True)
p.get_pixmap(matrix=fitz.Matrix(1.7, 1.7)).save(O / "Preview.png")
(O / "panels").mkdir(exist_ok=True)
for ch, bb in zip(
    "ABCDEFGHIJ",
    [
        (0, 0, 260, 226),
        (261, 0, W, 226),
        (0, 228, 256, 343),
        (258, 228, W, 343),
        (0, 346, 256, 446),
        (258, 346, W, 446),
        (0, 449, 298, H),
        (300, 447, W, 528),
        (300, 530, W, 608),
        (300, 611, W, H),
    ],
):
    q = fitz.open()
    rect = fitz.Rect(bb)
    pg = q.new_page(width=rect.width, height=rect.height)
    pg.show_pdf_page(pg.rect, doc, 0, clip=rect)
    q.save(O / "panels" / (ch + ".pdf"), deflate=True)
