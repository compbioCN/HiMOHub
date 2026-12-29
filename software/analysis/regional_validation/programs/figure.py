from himofig import *
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Rectangle
import qa_pdf

P = HERE / "programs/public"


def load(f):
    return pd.read_table(P / (f + ".tsv"))


c = load("Family_summary")
m = load("Program_activity")
votes = load("Consensus_genes")
seq = list(m.lineage.unique())
navy = "#173d64"
plum = "#6f4782"
orange = "#ed9552"


def text(a, x, y, s, b=False, ha="center", rot=0, va="center", size=9):
    a.text(
        x,
        y,
        s,
        weight="bold" if b else "normal",
        size=size,
        ha=ha,
        va=va,
        rotation=rot,
        clip_on=False,
    )


def init(fig, k, x, y, w, h, name=""):
    a = fig.panel(k, (x, y, w, h), name, (0, 0, 0, 0))
    a.set(xlim=(0, w), ylim=(h, 0))
    a.axis("off")
    return a


def box(a, x, y, w, h, color):
    a.add_patch(Rectangle((x, y), w, h, color=color, lw=0))


def top(fig):
    a = init(fig, "A", 0, 0, 100, 64, "Consensus NMF across 40 study sources")
    for x, label in [
        (1.1, "980 fits"),
        (23, "5,337 factors"),
        (52, "5,048 stable"),
        (80.9, "85 families"),
    ]:
        text(a, x, 9.35, label, False, "left")
    for x in [16.4, 45.5, 74.25]:
        a.annotate(
            "",
            (x + 5.8, 9.35),
            (x - 0.15, 9.35),
            arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.2),
        )
    heads = [
        "Early response",
        "S100 response",
        "IL1R2 response",
        "IFN response",
        "Cytotoxicity",
        "Complement / ECM",
        "Cell cycle",
        "Vascular response",
    ]
    gg = "CXCL8 IL1B CCL3 S100A12 VCAN S100A8 IL1R2 TPST1 IFI44L CXCL9 CXCL10 CD3D GZMB PRF1 C1QB LUM COL1A2 TOP2A MKI67 ICAM1 TNFAIP2".split()
    dx = 3.065
    centers = {g: 34.4 + i * dx for i, g in enumerate(gg)}
    for j, (k, clr) in enumerate(
        zip(heads, [RED, orange, GOLD, BLUE, PURPLE, TEAL, "#b4578a", "#459caf"])
    ):
        y = 15.4 + 3.74 * j
        text(a, 31.5, y, k, False, "right")
        if j % 2 == 0:
            box(a, 32.7, y - 1.8, 64.5, 3.6, "#eef4f6")
        sub = votes[votes.short == k].set_index("gene")
        for g in gg:
            if g in sub.index:
                a.scatter(centers[g], y, s=57 * sub.at[g, "share"], c=clr, ec="none")
    for g in gg:
        text(a, centers[g], 44.2, g, False, "center", 90, "top")
    text(a, 1.3, 48, "Source vote", True, "left")
    for x, r in zip([5, 14.5, 25], [0.25, 0.5, 1]):
        a.scatter(x, 54, s=57 * r, c=navy)
        text(a, x, 59, str(int(100 * r)) + "%")
    a = init(fig, "B", 100, 0, 83, 64, "Recurrent increases in tissue")
    t = c[c.bulk_pan_q.lt(0.05)].sort_values("bulk_pan_q")
    text(a, 62, 9.1, "q", True)
    text(a, 1.1, 9.1, "Disease–site pairs", False, "left")
    for j, r in enumerate(t.itertuples()):
        y = 14.2 + 4.42 * j
        v = r.up_contexts
        text(a, 33.6, y, r.short, False, "right")
        a.hlines(y, 35, 35 + 1.23 * v, color=TEAL, lw=1.45)
        a.scatter(35 + 1.23 * v, y, c=BLUE, s=19, zorder=4)
        text(a, 37.1 + 1.23 * v, y, int(v), False, "left")
        text(a, 60, y, format(r.bulk_pan_q, ".2g"), False, "left")
        if pd.notna(r.cell_BH):
            a.scatter(78, y, marker="D", color=plum, s=22)
    x = 78
    a.scatter(x, 9.1, c=plum, s=22, marker="D")


def heat(fig):
    a = init(fig, "C", 0, 64, 183, 183, "85 programs across 33 classes")
    mat = m.pivot(index="short", columns="lineage", values="z").loc[c.short, seq]
    labels = "T NK ILC B Plasma HSPC MK RBC MNP DC Neu Eos Baso Mast MG Astro Nrn OPC Oligo Glia CM Mural EC Fib Ste Adip Chon Odon Meso Mel Hep Chol Epi".split()
    assert len(seq) == len(labels)
    cm = LinearSegmentedColormap.from_list(
        "atlas", ["#306297", "#96cbe0", "#fafbfc", "#f9ddbb", "#f39267", "#ad3345"]
    )
    norm = TwoSlopeNorm(vmin=-1.3, vcenter=0, vmax=3.0)
    text(a, 68, 3.7, "z", True)
    for i in range(96):
        box(a, 82 + 0.235 * i, 2, 0.245, 3.4, cm(i / 95))
    text(a, 81, 3.7, "−1.3", False, "right")
    text(a, 105.7, 3.7, "3", False, "left")
    a.scatter(114, 3.6, c=plum, s=22, marker="D")
    text(a, 116.4, 3.6, "Donor recurrence", False, "left")
    box(a, 146, 2.1, 3, 3.1, "#b7bdc1")
    text(a, 150.5, 3.6, "Unavailable", False, "left")
    step = 3.57
    top = 28
    names = {
        "Cytotoxicity": "Cytotoxic · GZMB",
        "Early response": "Early · CXCL8",
        "S100 response": "S100 · S100A12",
        "IL1R2 response": "IL1R2 response",
        "IFN response": "IFN · IFI44L",
        "Cell cycle": "Cycle · TOP2A",
        "Complement / ECM": "C1QB / ECM",
        "Vascular response": "Vascular · ICAM1",
        "FOLR2 macrophages": "FOLR2 macrophages",
        "CD1 presentation": "CD1 · LYPD2",
        "pDC identity": "pDC · SCT",
        "Cell stress": "Stress · GADD45B",
        "Matrix turnover": "Matrix · CHI3L1",
        "Hyaluronan": "Hyaluronan · HAS1",
        "Lymphatic EC": "Lymphatic · PDPN",
        "Scavenger receptors": "Scavenger · MSR1",
        "Heat shock": "HSP · SERPINH1",
        "Platelets": "Platelets · PPBP",
        "Collagen": "Collagen · COL3A1",
        "Chitinases": "Chitinase · CHI3L1",
        "Gut secretion": "Gut · APOA1",
        "Epithelial stress": "Stress · PI3",
        "Immunoglobulin": "Ig · IGHG1",
        "Vascular ECM": "ECM · COL6A3",
        "Gland secretion": "Glands · SCGB1D2",
        "Contractility": "Contractile · WFDC1",
        "Endocrine": "Endocrine · PCSK1N",
        "Absorption": "Absorption · ENPP7",
        "Cornification": "Cornified · FLG2",
        "Hair keratins": "Hair · KRT32",
        "Tuft cells": "Tuft cells · RGS13",
        "Motile cilia": "Cilia · TMEM190",
        "Lipid handling": "Lipid · LINC01827",
        "Lipid remodeling": "Lipid · MMP9",
    }
    for half in [0, 1]:
        offset = 91.5 * half
        x0 = offset + 35.6
        dx = 1.66
        chunk = c.iloc[43 * half : 43 * (1 + half)]
        for j, k in enumerate(labels):
            x = x0 + dx * (j + 0.5)
            y = top - 2.68 - 11.35 * (j % 2)
            if j % 2:
                a.vlines(x, y + 0.5, top - 2.18, color="#9bafbd", lw=0.37)
            text(a, x, y, k, rot=90, va="bottom")
            box(a, x - dx * 0.5, top - 1.9, dx - 0.06, 1.43, LINE[seq[j]])
        for i, r in enumerate(chunk.itertuples()):
            y = top + i * step
            if pd.notna(r.cell_BH):
                a.scatter(offset + 2, y + step * 0.5, c=plum, marker="D", s=15)
            bold = r.bulk_pan_q < 0.05
            text(a, x0 - 0.85, y + step / 2, names.get(r.short, r.short), bold, "right")
            for j, v in enumerate(mat.loc[r.short].values):
                box(
                    a,
                    x0 + j * dx,
                    y,
                    dx - 0.036,
                    step - 0.085,
                    cm(norm(np.clip(v, -1.3, 3))) if np.isfinite(v) else "#b7bdc1",
                )
        for j in [5, 8, 14, 20, 29]:
            a.vlines(x0 + dx * j, top - 0.35, top + step * len(chunk), color="white", lw=0.66)
    text(a, 93, 180.7, "Bold labels indicate a cross-system increase", True, "left")


if __name__ == "__main__":
    p = Page("F2", 247)
    top(p)
    heat(p)
    p.save()
    print(qa_pdf.audit("F2", HERE / "output")[0][:10])
