from himofig import *
import qa_pdf
from maps16 import localmaps, here, dim
from art14 import anatomical
from assays import icons
from illustrations import chip, cytometer, chroms, lipid, histones
from matplotlib.patches import Wedge, Circle, Ellipse, Rectangle, PathPatch, Polygon
from matplotlib.path import Path as MPath
from matplotlib.colors import LinearSegmentedColormap, PowerNorm, to_rgb
from math import cos, sin, pi

old = ROOT / "HiMOHub_step14/overview"


def drawa(p, h):
    a = p.panel("A", (0, 0, 74, h), "260 projects, 240 source groups", (1, 6, 1, 0.15))
    s = pd.read_table(old / "specimens.tsv")
    s.to_csv(here / "specimens.tsv", sep="\t", index=False)
    tot = s.set_index("site14").profiles.to_dict()
    tot.update(
        Oral=tot["Gingiva"] + tot["Oral mucosa"] + tot["Dental pulp"],
        Joint=tot["Synovium"] + tot["Joint fluid"] + tot["Cartilage"],
        Lung=tot["Lung"] + tot["Airway"],
    )
    anatomical(a, {k: f"{v:,}" for k, v in tot.items()})
    for t in a.texts:
        x, y = t.get_position()
        t.set_position((x, y + (0.57 if t.get_text()[0].isdigit() else -0.57)))


def particle(a, x, y, nuc, sc=1):
    def ellipse(x1, y1, w, h, fill, edge="none", angle=0, lw=0.48):
        a.add_patch(
            Ellipse(
                (x + x1 * sc, y + y1 * sc), w * sc, h * sc, angle=angle, fc=fill, ec=edge, lw=lw
            )
        )

    if not nuc:
        t = np.linspace(0, 2 * pi, 150)
        r = 4.1 * (1 + 0.04 * np.sin(5 * t) + 0.026 * np.cos(7 * t))
        row = np.column_stack([x + sc * r * np.cos(t), y + sc * r * np.sin(t)])
        a.add_patch(Polygon(row, facecolor="#CFEDE4", edgecolor="#357E72", lw=0.66))
        a.add_patch(
            Polygon(
                [x, y] + 0.91 * (row - [x, y]), facecolor="#DEF4EE", edgecolor="#91C3BD", lw=0.45
            )
        )
        for j in range(6):
            phi = j * 1.13
            ellipse(2.75 * cos(phi), 2.8 * sin(phi), 1.2, 0.4, TEAL, angle=phi * 57 + 80)
        ellipse(-0.39, -0.17, 4.8, 3.6, "#9E96C7", "#7568A9", -32)
        ellipse(-0.87, -0.5, 1.6, 1.3, "#CAC3E8")
        ellipse(0.67, -0.16, 0.75, 0.66, PURPLE)
    else:
        ellipse(0, 0, 7.1, 7.1, "#DCD3E9", "#665CA9", lw=0.75)
        ellipse(0, 0, 6.4, 6.4, "#C5BBE3", "#9185C2", lw=0.45)
        for j in range(10):
            phi = j * pi * 0.2
            ellipse(3.38 * cos(phi), 3.38 * sin(phi), 0.56, 0.42, "#7566A6", angle=phi * 57)
        ellipse(0.59, 0.39, 2.36, 1.96, PURPLE, "#554B8D", -33)
        ellipse(-0.91, -1.09, 2.65, 1.04, "#E3DBEF", angle=-34)
        for j in range(7):
            ellipse(2.1 * cos(j), 2.3 * sin(j), 0.49, 0.39, "#9D92C5")


def drawb(p, h):
    w = 109
    a = p.panel("B", (74, 0, w, h), "", (0, 0, 0, 0))
    a.set(xlim=(0, w), ylim=(h, 0))
    a.axis("off")
    p.titles["B"] = "Cell and nuclear profiles by lineage"
    d = pd.read_table(here / "classes.tsv").set_index("lineage")
    for x, col, lab in [
        (12, TEAL, "18,770,949 cells (81.5%)"),
        (64, PURPLE, "4,260,858 nuclei (18.5%)"),
    ]:
        a.add_patch(Rectangle((x - 4.2, 1.72), 2.9, 2.9, fc=col, ec="none"))
        a.text(x, 3.18, lab, ha="left", va="center", weight="bold", size=10)
    # Equal outer sector per class. Direct labels give profile counts.
    names = {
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
        "Hepatocyte": "Hepatocytes",
        "Adipocyte": "Adipocytes",
        "Mast": "Mast cells",
        "Platelet": "Platelets/MKs",
        "Melanocyte": "Melanocytes",
        "Eosinophil": "Eosinophils",
        "ILC": "ILCs",
        "Erythroid": "Erythroid",
        "Chondrocyte": "Chondrocytes",
        "Mesothelial": "Mesothelial",
        "Basophil": "Basophils",
        "Cholangiocyte": "Cholangio.",
        "Glia": "Other glia",
        "HSPC": "HSPCs",
        "Cardiomyocyte": "Cardiomyoc.",
        "Stellate": "Stellate",
        "Odontoblast": "Odontoblasts",
    }
    cx = 54.7
    cy = (h + 6.1) / 2
    r = 20.1
    for side, g in [(-1, list(d.index[:17])), (1, list(d.index[17:]))]:
        for j, key in enumerate(g):
            row = d.loc[key]
            frac = row.cell / row.total
            angle = (j + 0.5) * 180 / len(g) - 90
            mid = angle if side == 1 else 180 - angle
            delta = 90 / len(g) - 0.58
            lo = mid - delta
            hi = mid + delta
            for m1, m2, c in [
                (lo, lo + (hi - lo) * frac, TEAL),
                (lo + (hi - lo) * frac, hi, PURPLE),
            ]:
                if m2 > m1:
                    a.add_patch(Wedge((cx, cy), r, m1, m2, width=6.60, fc=c, ec="none"))
            phi = np.deg2rad(mid)
            sx = cx + cos(phi) * (r + 0.27)
            sy = cy + sin(phi) * (r + 0.27)
            y = 8.5 + (h - 10.45) * (j / (len(g) - 1))
            ex = cx + side * (r + 1.05)
            # Short radial segment then straight leader to the count
            a.plot([sx, ex], [sy, y], lw=0.39, c="#496174")
            count = row.total
            val = f"{int(count):,}"
            if side < 0:
                a.text(1.35, y, names[key], ha="left", va="center")
                a.text(ex - 0.6, y, val, ha="right", va="center")
            else:
                a.text(ex + 0.60, y, val, ha="left", va="center")
                a.text(w - 1, y, names[key], ha="right", va="center")
    particle(a, cx - 5.1, cy - 6, False, 0.93)
    particle(a, cx + 5.0, cy - 6, True, 0.93)
    a.text(cx, cy + 0.6, "33 classes", ha="center", va="center", weight="bold", size=10)
    a.text(cx, cy + 5.0, "258 clusters", ha="center", va="center", size=9)


def qa(p):
    (here / "checks").mkdir(exist_ok=True)
    issues, docs, images = qa_pdf.audit("F1", p.dir.parent)
    qa_pdf.table(
        here / "checks/files.tsv",
        [
            "document",
            "glyphs",
            "fonts",
            "min_pt",
            "max_pt",
            "raster_images",
            "min_dpi",
            "minimum_text_margin_pt",
        ],
        docs,
    )
    qa_pdf.table(here / "checks/flags.tsv", ["doc", "level", "check", "details"], issues)
    qa_pdf.table(
        here / "checks/images.tsv",
        ["document", "image", "width_px", "height_px", "effective_dpi"],
        images,
    )
    print("Issues", len(issues), issues[:8])
    print("Docs", docs)


def drawd(p, Y, h):
    a = p.panel("D", (0, Y, 183, h), "3,151 registrations across 25 assays", (0, 0, 0, 0))
    a.axis("off")
    a.set(xlim=(0, 183), ylim=(h, 0))
    source = pd.read_table(old / "assays.tsv")
    totals = source.set_index("assay").entries
    directory = pd.read_table(ROOT / "HiMOHub_step14/release/Study_directory.tsv")
    assert totals.to_dict() == directory.groupby("assay").size().to_dict()
    groups = [
        (
            "Cell profiling",
            31.5,
            TEAL,
            [
                ("sc/snRNA", "sc/snRNA"),
                ("CITE / AbSeq", "CITE/AbSeq"),
                ("TCR / BCR", "TCR/BCR"),
                ("Flow", "Flow"),
                ("CyTOF", "CyTOF"),
            ],
        ),
        (
            "RNA profiling",
            30,
            BLUE,
            [
                ("Bulk RNA", "Bulk RNA"),
                ("Microarray", "Microarray"),
                ("Small RNA", "Small RNA"),
                ("Targeted RNA", "Targeted"),
                ("Other ncRNA", "Other ncRNA"),
            ],
        ),
        (
            "Tissue and protein",
            35,
            RED,
            [
                ("Spatial RNA", "Spatial RNA"),
                ("Spatial protein", "Spatial protein"),
                ("Histology", "Histology"),
                ("Proteomics", "Proteomics"),
                ("Protein panel", "Protein panel"),
            ],
        ),
        (
            "Epigenomics",
            27,
            PURPLE,
            [("DNA methylation", "DNAme"), ("ATAC", "ATAC-seq"), ("ChIP", "ChIP-seq")],
        ),
        ("Genetics", 24, BLUE, [("GWAS", "GWAS"), ("eQTL", "eQTL"), ("pQTL", "pQTL")]),
        (
            "Metabolites / microbes",
            35.5,
            TEAL,
            [
                ("Metabolomics", "Metabolomics"),
                ("Lipidomics", "Lipidomics"),
                ("16S", "16S rRNA"),
                ("HOMIM", "HOMIM"),
            ],
        ),
    ]
    assert {j for _, _, _, grp in groups for j, k in grp} == set(totals.index)
    assert len(totals) == 25 and totals.sum() == 3151
    # Connect the registration total to each illustrated branch.
    centers = []
    u = 0
    records = []
    for i, (title, w, col, grp) in enumerate(groups):
        x = u + w / 2
        centers.append(x)
        if i == 0:
            chip(a, x - 6.5, 10.05)
            cytometer(a, x + 6.41, 10.5)
        if i == 1:
            icons(a, 0, x, 10.77, 0.95)
        if i == 2:
            icons(a, 1, x - 7.3, 10.57, 0.84)
            icons(a, 2, x + 7.65, 10.73, 0.88)
        if i == 3:
            histones(a, x, 11.0)
        if i == 4:
            chroms(a, x, 9.30)
            icons(a, 5, x, 13.65, 0.63)
        if i == 5:
            icons(a, 6, x - 11.8, 10.55, 0.58)
            lipid(a, x - 1.6, 10.7)
            icons(a, 7, x + 9.65, 10.7, 0.78)
        off = 0.44
        a.text(x, 17.20 + off, title, ha="center", va="center", size=9, weight="bold")
        a.plot([u + 1.8, u + w - 1.8], [19.4 + off] * 2, lw=0.75, c=col)
        for j, (k, n) in enumerate(grp):
            sy = 21.42 + off + j * (12.74 - off) / (len(grp) - 1)
            # Short assay markers are attached to the family above.
            a.text(u + 2.0, sy, n, ha="left", va="center", size=9)
            a.text(u + w - 1.97, sy, f"{totals[k]:,}", ha="right", va="center", size=9)
            records.append([title, n, k, totals[k]])
        u += w
    assert sum(w for _, w, _, _ in groups) == 183
    pd.DataFrame(records, columns=["heading", "label", "assay", "entries"]).to_csv(
        here / "assays.tsv", sep="\t", index=False
    )


def drawe(p, Y, h):
    a = p.panel("E", (0, Y, 183, h), "Subtype composition across tissues", (0, 0, 0, 0))
    a.axis("off")
    a.set(xlim=(0, 183), ylim=(h, 0))
    # Shared site axis. Each value is the median of within-donor shares within the named class.
    sites = ["Airway", "Lung", "Colon", "Ileum", "Gingiva", "Skin", "Endometrium"]
    headers = [
        ("Epithelial", "Epithelial cells", ["MUC5AC", "RSPH1", "MUC2", "FABP2", "KRT1", "SCGB2A1"]),
        ("T", "T cells", ["TRDC", "FGFBP2", "GZMK", "CCR6", "FOXP3"]),
        ("MonoMac", "Monocytes / Mφ", ["IL1B", "FABP4", "C1QA", "VCAN", "FOLR2"]),
        ("Fibroblast", "Fibroblasts", ["NPNT", "ACTA2", "PI16", "IL6", "LEFTY2"]),
    ]
    tab = pd.read_table(here / "site_shares.tsv").set_index(["class", "site", "marker"])
    records = []
    cmap = LinearSegmentedColormap.from_list(
        "frequency", ["#F7FBFA", "#D2ECE6", "#96D3C4", "#65BBAC", "#639CB9", "#7492BB", "#867FB9"]
    )
    norm = PowerNorm(0.5, vmin=0, vmax=100)
    a.text(123, 3.1, "Median within-class share (%)", ha="right", va="center")
    for z in range(101):
        a.add_patch(Rectangle((128 + z * 0.46, 1.6), 0.49, 2.65, lw=0, fc=cmap(z / 100)))
    for z in (0, 5, 20, 50, 100):
        a.text(
            (126.5 if z == 0 else (177.3 if z == 100 else 128 + norm(z) * 46)),
            2.96,
            str(z),
            ha="center",
            va="center",
        )
    dx = 7.30
    dy = 2.94
    row0 = 9.28
    start = 21.30
    for j, site in enumerate(sites):
        a.text(start - 0.95, row0 + (j + 0.5) * dy, site, va="center", ha="right")
    for g, title, markers in headers:
        w = len(markers) * dx
        a.text(start + w / 2, 6.92, title, size=9, weight="bold", va="center", ha="center")
        a.plot([start + 0.28, start + w - 0.28], [8.74, 8.74], lw=0.95, color=LINE[g])
        for k, marker in enumerate(markers):
            x = start + k * dx
            a.text(
                x + dx * 0.87,
                row0 + len(sites) * dy + 0.36,
                marker,
                va="top",
                ha="right",
                rotation=30,
                rotation_mode="anchor",
                size=9,
            )
            for j, site in enumerate(sites):
                y = row0 + j * dy
                s = tab.loc[(g, site, marker)]
                assert s.donor_ids >= 18
                v = s["median"]
                records.append([g, site, marker] + list(s))
                a.add_patch(Rectangle((x, y), dx, dy, facecolor=cmap(norm(v)), ec="white", lw=0.43))
                if v >= 5:
                    a.text(x + dx / 2, y + dy / 2, f"{v:.0f}", va="center", ha="center", size=9)
        start += w + 1.95
    out = pd.DataFrame(records, columns=["class", "site", "marker"] + list(tab.columns)).astype(
        {k: int for k in ["donor_ids", "blocks", "cells", "subset"]}
    )
    out.to_csv(here / "F1E.tsv", sep="\t", index=False)
    q = pd.read_table(here / "marker_all.tsv").rename(columns={"lineage": "class"})
    matched = out.merge(q, on=["class", "site", "marker"], how="left", validate="one_to_one")
    assert len(matched) == 147 and matched.assayed_donors.notna().all()
    assert matched.drop_duplicates(["class", "site"]).cells.sum() == 3380169
    shown = matched[matched["median"] >= 5]
    assert (
        len(shown) == 56 and shown.paired_donors.min() == 14 and (shown.median_log2_ratio > 0).all()
    )
    matched.to_csv(here / "marker_support.tsv", sep="\t", index=False)


if __name__ == "__main__":
    p = Page("F1", 247)
    drawa(p, 59)
    drawb(p, 59)
    if "--skip-c" not in sys.argv:
        localmaps(p, 59, 112)
    drawd(p, 171, 36)
    drawe(p, 207, 40)
    if "--preview" in sys.argv:
        p.fig.savefig(here / "preview.png", dpi=170)
    else:
        p.save()
        qa(p)
