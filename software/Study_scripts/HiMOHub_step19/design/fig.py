from himofig import *
from data import D, U, O, V, read
import matplotlib.patches as patches
from matplotlib.path import Path as MPath
from matplotlib.transforms import Affine2D
from matplotlib.colors import LinearSegmentedColormap
import numpy as np, math
import pymupdf as pdf
import qa_pdf
import shutil

mpl.rcParams["svg.fonttype"] = "path"


def block(a, x, y, w, h, fc, ec="none", lw=0.4):
    a.add_patch(patches.Rectangle((x, y), w, h, facecolor=fc, edgecolor=ec, lw=lw))


def txt(a, x, y, s, b=False, ha="left", size=9, **kw):
    a.text(
        x,
        y,
        s,
        size=size,
        weight="bold" if b else "normal",
        ha=ha,
        va="center",
        color="black",
        **kw,
    )


def line(a, x1, y1, x2, y2, c, lw=0.55, **kw):
    a.plot([x1, x2], [y1, y2], color=c, linewidth=lw, solid_capstyle="round", **kw)


def ell(a, x, y, w, h, fc, ec="none", lw=0.53, deg=0):
    a.add_patch(patches.Ellipse((x, y), w, h, angle=deg, facecolor=fc, edgecolor=ec, lw=lw))


def panel(key, w, h):
    fig = plt.figure(figsize=(w / 25.4, h / 25.4), dpi=160, layout=None)
    a = fig.add_axes([0, 0, 1, 1])
    a.set(xlim=(0, w), ylim=(h, 0))
    a.set_axis_off()
    a.text(0.7, 0.65, key, size=14, weight="bold", va="top", ha="left")
    return fig, a


def export(f, key):
    f.savefig(O / ("panels/F1" + key + ".pdf"), dpi=600)
    f.savefig(D / ("F1" + key + ".svg"), dpi=600)
    f.savefig(D / ("F1" + key + ".png"), dpi=255)
    plt.close(f)


short = {
    "T": "T cells",
    "MonoMac": "Mono./Mφ",
    "Epithelial": "Epithelial",
    "Neuron": "Neurons",
    "B": "B cells",
    "Fibroblast": "Fibroblasts",
    "NK": "NK cells",
    "Plasma": "Plasma",
    "Oligodendrocyte": "Oligodend.",
    "Endothelial": "Endothelial",
    "Mural": "Mural",
    "Astrocyte": "Astrocytes",
    "OPC": "OPCs",
    "Microglia": "Microglia",
    "DC": "DCs",
    "Neutrophil": "Neutrophils",
    "Hepatocyte": "Hepatocyte",
    "Adipocyte": "Adipocytes",
    "Mast": "Mast cells",
    "Platelet": "Platelet/MK",
    "Melanocyte": "Melanocyte",
    "Eosinophil": "Eosinophils",
    "ILC": "ILCs",
    "Erythroid": "Erythroid",
    "Chondrocyte": "Chondro.",
    "Mesothelial": "Mesothelial",
    "Basophil": "Basophils",
    "Cholangiocyte": "Cholangio.",
    "Glia": "Other glia",
    "HSPC": "HSPCs",
    "Cardiomyocyte": "Cardiomyo.",
    "Stellate": "Stellate",
    "Odontoblast": "Odontoblast",
}


def save_list():
    f, a = panel("B", 109, 59)
    c = read(U / "classes.tsv").set_index("lineage")
    k = read(U / "clusters.tsv")
    # Legend. The pale bars show shares of expression profiles. Saturated tiles show the mix inside each cluster.
    for x, key, fill in [(7, "18,770,949 cells", TEAL), (40, "4,260,858 nuclei", PURPLE)]:
        ell(a, x + 1.35, 3.24, 2.8, 2.8, fill)
        txt(a, x + 3.9, 3.28, key, True)
    for i, fill in enumerate([TEAL, GOLD, PURPLE]):
        block(a, 74 + i * 0.97, 1.96, 0.8, 2.55, fill)
    txt(a, 78, 3.28, "258 named clusters", True)
    for j, (lin, o) in enumerate(c.iterrows()):
        side = int(j >= 17)
        x = side * 54.9
        y = 7.93 + 3.055 * (j - 17 * side)
        txt(a, x + 0.5, y, short[lin])
        start = x + 29.6
        w = 7.2
        h = 2.02
        block(a, start, y - h / 2, w * (1 - o.nuclear_share), h, TEAL)
        block(a, start + w * (1 - o.nuclear_share), y - h / 2, w * o.nuclear_share, h, PURPLE)
        n = int(o.profiles)
        val = (
            f"{n / 1e6:.2f}M"
            if n >= 1e6
            else f"{n / 1e3:.0f}k"
            if n >= 1e5
            else f"{n / 1e3:.1f}k"
            if n >= 1000
            else str(n)
        )
        txt(a, x + 28.6, y, val, ha="right")
        for i, r in enumerate(k[k.lineage == lin].sort_values("class_order").itertuples()):
            color = TEAL if r.nuclear_share < 0.10 else PURPLE if r.nuclear_share > 0.90 else GOLD
            block(a, x + 37.8 + i * 0.61, y - 1.08, 0.48, 2.16, color)
    line(a, 54.3, 6.6, 54.3, 58, "#CBDDE3", 0.57)
    for i, c in enumerate([TEAL, GOLD, PURPLE]):
        xx = [55.5, 72.7, 91.2][i]
        block(a, xx, 55.45, 1.1, 2.3, c)
        txt(a, xx + 1.9, 56.57, ["Cell 167", "Mix 15", "Nuc. 76"][i])
    for ext, dpi in [("pdf", 600), ("svg", 600), ("png", 255)]:
        f.savefig(D / ("list." + ext), dpi=dpi)
    plt.close(f)


class Icon:
    def __init__(self, a, x, y, scale=1):
        self.a = a
        self.tr = Affine2D().scale(scale).translate(x, y) + a.transData

    def add(self, q):
        q.set_transform(self.tr)
        self.a.add_patch(q)

    def e(self, x, y, w, h, face, edge="none", lw=0.4, deg=0):
        self.add(patches.Ellipse((x, y), w, h, angle=deg, facecolor=face, edgecolor=edge, lw=lw))

    def box(self, x, y, w, h, r, face, edge="none", lw=0.42):
        self.add(
            patches.FancyBboxPatch(
                (x, y),
                w,
                h,
                f"round,pad=0,rounding_size={r}",
                facecolor=face,
                edgecolor=edge,
                lw=lw,
            )
        )

    def path(self, s, ec, fc="none", lw=0.43):
        v = []
        codes = []
        c = {"M": 1, "L": 2, "Q": 3, "C": 4}
        for term in s.split("|"):
            q = term.strip()
            arr = np.array([float(k) for k in q[1:].split()]).reshape(-1, 2)
            codes.extend([c[q[0]]] * len(arr))
            v.extend(arr)
        self.add(
            patches.PathPatch(
                MPath(v, codes), fc=fc, ec=ec, lw=lw, joinstyle="round", capstyle="round"
            )
        )


def tube(a, x, y, kind):
    i = Icon(a, x, y, 1.12)
    s = kind == "serum"
    lymph = kind == "pbmc"
    i.box(-1.86, -4.55, 3.72, 9.7, 1.64, "#EEF7FB", "#406984", 0.58)
    i.box(-1.50, -1.44, 3, 6.22, 1.33, "#DA5044" if not s else "#F3B953")
    i.box(-1.5, -1.67, 3, 2.3, 0.1, "#DF6653" if not s else "#F7C96B")
    i.e(0, -1.67, 3, 0.72, "#FF9586" if not s else "#FCE5A7")
    if lymph:
        i.box(-1.5, -1.67, 3, 2.6, 0, "#FACD76")
        i.e(0, -1.67, 3, 0.72, "#FCE5A7")
        i.box(-1.5, 0.5, 3, 0.57, 0.05, "#FEFAF6")
        for k in range(4):
            i.e(-1.13 + k * 0.72, 0.78, 0.36, 0.3, PURPLE)
    i.box(-1.32, -3.14, 0.5, 6.65, 0.2, "#FFF9F2A8")
    cap = "#D08A27" if s else "#6356A4" if lymph else "#9E4259"
    fill = "#F0B762" if s else "#9485CF" if lymph else "#D46375"
    i.box(-2.16, -5.16, 4.32, 1.94, 0.32, fill, cap, 0.53)
    for k in range(6):
        i.box(-1.79 + k * 0.65, -4.81, 0.23, 1.24, 0.08, cap)
    i.e(0, -5.09, 4.2, 0.63, "#FBDB9B" if s else "#BFB5EA" if lymph else "#EE98A3", cap, 0.36)
    for k in range(4):
        i.box(0.68, -0.1 + k, 1, 0.18, 0.08, "#FFE0C5" if not s else "#FFFAE4")


def intestine(a, x, y, colon=True):
    i = Icon(a, x, y, 1.11)
    path = "M-3.7 3.3|C-5.6 3.3 -4 -2.3 -4.8 -3.6 -5.5 -5.7 -2 -3.8 -.2 -4.3 2.4 -4.7 5.1 -5.8 4.9 -3.3 4.3 -1.2 5.5 2.4 4.1 2.7 2.8 3.2 .4 2.4 .3 4.9"
    for lw, c in [
        (6.4, "#99544F" if colon else "#AA9AAB"),
        (5.45, "#EA9187" if colon else "#D8CFD3"),
        (3.3, "#F6BBB2" if colon else "#E9E1E1"),
    ]:
        i.path(path, c, lw=lw)
    for x0, y0, ang in [
        (-4.55, 2, 0),
        (-4.55, 0.6, 2),
        (-4.65, -0.8, 4),
        (-4.65, -2.1, -6),
        (-3.52, -4.16, 96),
        (-2, -4.08, 97),
        (-0.55, -4.15, 90),
        (0.9, -4.52, 80),
        (2.33, -4.75, 86),
        (3.7, -4.83, 98),
        (4.78, -2.48, 1),
        (4.8, -1.18, 1),
        (4.8, 0.2, -5),
        (4.72, 1.5, 8),
        (3.4, 2.73, 90),
        (2.1, 2.8, 88),
        (0.97, 3.6, 50),
    ]:
        i.e(x0, y0, 1.6, 0.22, "#C57067" if colon else "#B9A7B0", deg=ang)
    i.path("M-4.0 3.8|Q-3.6 4.75 -4.55 5.05", "#A45F58", lw=1)
    small = "M-1.9 -3.55|C-1.9 -2 3.42 -3.55 3.3 -1.96 3.25 -.25 -3.22 -2.1 -3.17 -.43 -3.13 1.25 3.3 -.45 3.03 1.25 2.89 2.75 -1.46 .48 -2 2.32|Q-2.22 3.15 -3.56 2.85"
    for lw, c in [(3.85, "#B07651"), (3.08, "#F8CB99"), (1.3, "#FFEDD4")]:
        i.path(small, c, lw=lw)
    if not colon:
        for lw, c in [(4.5, "#306B96"), (3.1, "#80C5DD")]:
            i.path("M2.91 1.46|C2.83 2.75 -1.46 .48 -2 2.32|Q-2.22 3.15 -3.56 2.85", c, lw=lw)


def skin(a, x, y):
    i = Icon(a, x, y, 1.04)
    i.box(-6.3, -2.66, 12.6, 7.44, 0.51, "#FFE7AD", "#AE745A")
    for k in range(10):
        i.e(
            -5.56 + k * 1.21,
            4.01 - 0.27 * (k % 2),
            1.25,
            1.38,
            "#FFDD79",
            "#E49842",
            lw=0.28,
            deg=k * 45,
        )
    i.box(-6.3, -2.76, 12.6, 5.69, 0.22, "#FDBBA6", "#CE8870")
    i.path(
        "M-6.3 -2.65|L6.3 -2.65 6.3 -.91|Q5 -2.23 4 0 3 .75 2.4 -.77 1.1 -1.9 .2 -.32 -.7 1.05 -1.8 -.8 -2.72 -2.28 -3.7 -.57 -4.6 .54 -5.2 -.65 -5.63 -1.22 -6.3 -.91|L-6.3 -2.65",
        "#B7685C",
        "#EA9187",
    )
    i.path("M-6.3 -2.55|C-3 -3.1 -1 -2.32 2 -2.96|Q5 -3.15 6.3 -2.84", "#9E5746", lw=2.05)
    i.path("M-6.3 -2.55|C-3 -3.1 -1 -2.32 2 -2.96|Q5 -3.15 6.3 -2.84", "#FAD895", lw=1.2)
    for k in [-3.2, 0.5, 4.35]:
        i.e(k + 0.53, 0.33, 1.39, 4.46, "#E29374", "#AF664D", deg=-14)
        i.e(k + 0.51, 0.53, 0.58, 3.08, "#A86145", deg=-14)
        i.path(f"M{k + 0.72} 1.15|Q{k} -3.8 {k - 2.1} -5.26", "#704334", lw=0.98)
        i.e(k - 0.15, -0.03, 1.29, 0.95, "#F9DC68", "#B87636", deg=-34)
    for c, d in [(BLUE, 0.13), ("#BE4752", -0.19)]:
        i.path(
            f"M-6 {2.56 + d}|Q-4.1 {1.41 + d} -1.2 {2.11 + d} 1.5 {3.04 + d} 5.9 {2 + d}",
            c,
            lw=0.52,
        )
    for k in range(6):
        i.e(-5.51 + k * 2.13, 1.19, 0.83, 0.3, "#DF847E", deg=(-1) ** k * 17)


def lungs(a, x, y):
    i = Icon(a, x, y, 1.14)
    for sig in [-1, 1]:
        b = i.tr
        i.tr = Affine2D().scale(sig, 1) + b
        i.path(
            "M.95 -1.93|C3.1 -5.39 5.58 -1.28 5.54 3.64 5.5 5.68 3.4 4.37 1.15 3.99 .05 3.9 .06 .15 .95 -1.93",
            "#A45859",
            "#F6B4B0",
            0.53,
        )
        i.path("M5.15 2.5|Q4.55 1.37 2 .99", "#DD8A8D")
        if sig < 0:
            i.path("M4.88 -.05|Q3.57 .54 2.52 .42", "#DD8A8D")
        for lw, col in [(2.4, "#3D7499"), (1.46, "#9CD3E6")]:
            i.path("M0 -4.9|L0 -1.15 2.1 .16 3.07 2.79", col, lw=lw)
        for u in [
            "M1.71 -.12|L2.65 -1.3 2.4 -2.17",
            "M2.61 -1.22|L3.81 -1.01",
            "M2.4 1|L4.07 .74",
            "M2.59 1.48|L1.65 2.73",
            "M2.97 2.54|L4.21 2.71",
        ]:
            i.path(u, "#3F779A", lw=0.92)
        i.tr = b
    for j in range(6):
        i.box(-0.53, -4.87 + j * 0.61, 1.06, 0.28, 0.12, "#7CBACF", "#39668C", 0.2)


def brain(a, x, y):
    i = Icon(a, x, y, 1.09)
    i.path("M-.18 1.04|L1.02 5.05 1.98 5.05 1.62 3.42 3.9 .82", "#8A6793", "#D3B2D6")
    i.e(3, 2.43, 4.2, 2.32, "#BE9BCF", "#866797", deg=-19)
    for j in range(3):
        i.path(f"M2 {2 + j * 0.42}|L4.26 {1.42 + j * 0.47}", "#8E669E")
    path = "M-4.73 -.07|C-6.32 -2.11 -4.36 -3.56 -3.51 -3.41 -3.47 -4.6 -1.72 -5.11 -.88 -4.72 .53 -5.7 2.11 -4.58 2.38 -4.16 4.4 -4.23 5.47 -2.23 5.1 -1.43 6.88 .29 5.47 2.09 3.96 1.9 3 2.31 1.35 1.29 .83 1.68 -.99 3.6 -2.93 2.47 -3.01 1.32 -4.1 1.78 -5.09 .92 -4.73 -.07"
    for lw, c in [(3.05, "#427DA2"), (2.4, "#A3DEEC"), (0.52, "#936BA0")]:
        i.path(path, c, "#DFCEE8", lw)
    for u in [
        "M-3.51 -3.41|Q-3.77 -1.83 -2.12 -1.93",
        "M-4.73 -.07|Q-3.56 -.94 -2.22 -.52",
        "M-3.01 1.32|Q-1.93 1.11 -1.3 .05",
        "M-.88 -4.72|Q-1.15 -3.63 -2.34 -3.06",
        "M.17 1.91|Q-1.19 .36 .64 -.45",
        "M2.38 -4.15|Q1.03 -3.53 1.31 -2.67",
        "M4 -2.67|Q2.26 -2.2 2.89 -.68",
        "M4.1 1.7|Q2.54 .24 5.1 -1.43",
        "M.06 -3.5|Q-.32 -2.39 .42 -1.84",
    ]:
        i.path(u, "#986CA4", lw=0.48)
    for lw, c in [(2.35, "#367DA0"), (1.41, "#86D0E9")]:
        i.path("M-1.84 -1.06|Q.02 -2.2 1.65 -.39 1.17 .02 .96 .85", c, lw=lw)


def E():
    f, a = panel("E", 183, 40)
    txt(a, 6.7, 3.4, "Index cohorts", True, size=10)

    def dot(x, y, mode):
        m, c = [("o", RED), ("D", TEAL), ("s", PURPLE)][mode]
        a.scatter([x], [y], s=17, marker=m, c=c, edgecolors="none")

    for i, (x, lab) in enumerate([(62, "Same day"), (97, "Same visit"), (134, "Donor ID only")]):
        dot(x, 3.3, i)
        txt(a, x + 2.7, 3.4, lab, True)
    for j, (x, title, kind) in enumerate(
        [
            (18, "Serum + gut", "serum"),
            (54.8, "Blood + ileum", "pbmc"),
            (91.5, "Blood + skin", "blood"),
            (128.1, "Blood + sputum", "blood"),
            (164.75, "Blood + CSF", "pbmc"),
        ]
    ):
        y = 12.47
        tube(a, x - 10.3, y, kind)
        if j == 0:
            intestine(a, x + 7.65, y)
        if j == 1:
            intestine(a, x + 7.65, y, False)
        if j == 2:
            skin(a, x + 7.65, y + 0.12)
        if j == 3:
            lungs(a, x + 7.65, y)
        if j == 4:
            brain(a, x + 7.65, y)
        line(a, x - 6.1, y, x - 0.48, y, "#49799E", 0.7)
        for dx in [-6.1, -0.48]:
            ell(a, x + dx, y, 1.4, 1.4, "#689CBC", "#3E7098")
        title_gap = 21.68
        txt(a, x, title_gap, title, True, "center", size=10)
        if j < 4:
            line(a, x + 18.36, 8, x + 18.36, 38.35, "#C3D6DF", 0.54)

    def tag(x, y, label, kind):
        width = (
            mpl.textpath.TextPath(
                (0, 0), label, size=9, prop=fm.FontProperties(family="Arial", weight="bold")
            )
            .get_extents()
            .width
            * 25.4
            / 72
        )
        dot(x - width / 2 - 1.45, y, kind)
        txt(a, x + 1.35, y, label, True, "center")

    tag(18, 26.3, "IBDome (186)", 0)
    txt(a, 18, 31.11, "118 CD, 68 UC", ha="center")
    txt(a, 18, 35.68, "Two sites in 49", ha="center")
    tag(54.8, 26.3, "IBDverse (64)", 2)
    txt(a, 54.8, 31.11, "Crohn disease", ha="center")
    txt(a, 54.8, 35.68, "Single-cell RNA", ha="center")
    tag(91.5, 26.3, "Psoriasis (60)", 1)
    txt(a, 91.5, 31.11, "Adalimumab (28)", ha="center")
    txt(a, 91.5, 35.68, "Ustekinumab (32)", ha="center")
    tag(128.1, 26.3, "COPD", 1)
    txt(a, 128.1, 31.11, "Stable (28)", ha="center")
    txt(a, 128.1, 35.68, "Exacerbation (44)", ha="center")
    for j, (tagline, typ) in enumerate(
        [("GSE194078 (9)", 2), ("GSE133028 (12)", 1), ("GSE138266 (5)", 2)]
    ):
        tag(164.75, 26.3 + j * 4.65, tagline, typ)
    export(f, "E")


def assemble():
    F = V / "output/F1"
    meta = json.loads((F / "F1.json").read_text())
    meta["titles"]["B"] = "Cell and nuclear contributions to 258 named clusters"
    meta["titles"]["E"] = "Index cohorts"
    doc = pdf.open()
    mm = 72 / 25.4
    page = doc.new_page(width=183 * mm, height=247 * mm)
    for letter in "ABDEC":
        x, y, w, h = meta["boxes"][letter]
        name = "F1" + letter + ".pdf"
        out = O / "panels" / name
        if letter in "ACD":
            src = F / "panels" / name
            assert not out.is_symlink()
            shutil.copyfile(src, out)
            assert src.read_bytes() == out.read_bytes()
        with pdf.open(out) as panel:
            page.show_pdf_page(pdf.Rect(x * mm, y * mm, (x + w) * mm, (y + h) * mm), panel, 0)
    doc.save(O / "F1.pdf", garbage=4, deflate=True)
    page.get_pixmap(dpi=170).save(O / "F1.png")
    doc.close()
    (O / "F1.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2))
    issues, docs, images = qa_pdf.audit("F1", O.parent)
    for nm, rs in [("issues", issues), ("docs", docs), ("images", images)]:
        pd.DataFrame(rs).to_csv(D / (nm + ".tsv"), sep="\t", index=False)
    print("QA", len(issues), issues[:15])


if __name__ == "__main__":
    save_list()
