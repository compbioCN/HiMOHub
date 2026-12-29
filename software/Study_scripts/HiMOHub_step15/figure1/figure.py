from newmap import *
from art14 import anatomical
from assays import drawd, Wedge
from scipy.stats import ttest_1samp
from qa_pdf import audit
import argparse


def drawa(p, h):
    a = p.panel("A", (0, 0, 74, h), "260 projects, 240 source groups", (1, 6, 1, 0.1))
    s = pd.read_table(prev / "overview/specimens.tsv")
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


def drawb(p, h):
    a = p.panel("B", (74, 0, 109, h), "Paired changes in T cell composition", (0, 0, 0, 0))
    a.axis("off")
    a.set(xlim=(0, 109), ylim=(h, 0))
    rows = pd.read_table(here / "Tcell_paired.tsv")
    rows = rows[rows.figure].copy()
    rows["marker"] = rows.subtype.str.split("+").str[0]
    labs = {k: k for k in ["FGFBP2", "FOXP3", "TRDC", "LTB"]}
    print(rows.marker.unique())
    assert len(rows) == 8
    for i, (name, col, mark, X) in enumerate([("Ileum", RED, "o", 36), ("CSF", BLUE, "D", 70)]):
        var = rows[rows.site == name].set_index("marker")
        a.plot([X - 3], [9.65], mark, c=col, ms=5)
        a.text(
            X,
            9.65,
            name + " (n = " + str(var.pairs.iloc[0]) + ")",
            va="center",
            ha="left",
            size=9.5,
            weight="bold",
        )
    a.text(1.8, 9.65, "T cell label", va="center", weight="bold")
    a.text(96, 9.65, "BH q", va="center", weight="bold", ha="center")
    X = lambda n: 23 + (n + 30) * 0.84
    for i, (gene, lab) in enumerate(labs.items()):
        y = 17.1 + i * 9.3
        if i > 0:
            a.plot([1.7, 107], [y - 4.65] * 2, lw=0.43, c="#D8E1E7")
        a.text(1.8, y, lab, ha="left", va="center")
        for j, (site, col, m) in enumerate([("Ileum", RED, "o"), ("CSF", BLUE, "D")]):
            t = rows[(rows.site == site) & (rows.marker == gene)].iloc[0]
            v = y + (j - 0.5) * 3.9
            a.plot([X(t.lo), X(t.hi)], [v, v], lw=1.12, c=col)
            a.plot([X(t.lo), X(t.hi)], [v, v], lw=0.5, ls="", marker="|", markersize=3.8, c=col)
            a.plot(X(t.mean_pp), v, marker=m, ls="", c=col, ms=4.3, mec="white", mew=0.34)
            q = (
                f"{t.q:.3g}"
                if t.q >= 0.001
                else f"{t.q:.1e}".replace("e-0", "e−").replace("e-", "e−")
            )
            a.plot(88.5, v, marker=m, ls="", c=col, ms=3.3)
            a.text(107, v, q, ha="right", va="center")
    a.plot([X(0)] * 2, [12.6, 49.8], lw=0.63, ls=(0, (2.0, 2.0)), c="#333333", zorder=-2)
    a.plot([X(-30), X(40)], [49.22, 49.22], c="black", lw=0.65)
    for i in [-20, 0, 20, 40]:
        a.plot([X(i)] * 2, [49.2, 50], lw=0.6, c="black")
        a.text(X(i), 52, f"{i}".replace("-", "−"), ha="center", va="center")
    a.text(X(5), 56.1, "Local sample − blood (percentage points)", ha="center", va="center")


def drawe(p, y, h):
    a = p.panel("E", (0, y, 183, h), "Anatomical sampling", (0, 0, 0, 0))
    a.axis("off")
    a.set(xlim=(0, 183), ylim=(h, 0))
    for x, lab, c in [(65, "18,770,949 cells", TEAL), (102, "4,260,858 nuclei", PURPLE)]:
        a.scatter(x, 3.1, s=25, c=c, marker="s")
        a.text(x + 2.8, 3.1, lab, va="center")
    a.text(181, 3.1, "33 specimen groups", va="center", ha="right")
    tab = pd.read_table(here / "specimens.tsv").set_index("site14")
    assert len(tab) == 34 and tab.profiles.sum() == 23031807
    top = [
        "Blood",
        "Marrow",
        "Lymph node",
        "CSF",
        "Brain",
        "Artery",
        "Heart",
        "Liver",
        "Kidney",
        "Peritoneum",
        "Adipose",
        "Endometrium",
        "Ovary",
        "Cartilage",
        "Joint fluid",
        "Synovium",
        "No site",
    ]
    lower = [
        "Oral mucosa",
        "Gingiva",
        "Dental pulp",
        "Glands",
        "Esophagus",
        "Stomach",
        "Duodenum",
        "Small bowel",
        "Intestine",
        "Ileum",
        "Colon",
        "Rectum",
        "Skin",
        "Nose",
        "Airway",
        "Lung",
        "BAL",
    ]
    assert set(tab.index) == set(top + lower)
    for i, sites in enumerate([lower, top]):
        cx = 45.75 + i * 91.5
        cy = (h + 6) / 2
        r = (h - 8) * 0.5
        for j, site in enumerate(sites):
            t = tab.loc[site]
            ratio = t.cell / t.profiles
            mid = -90 + (j + 0.25) * 360 / 17
            step = 360 / 17 - 0.96
            lo, hi = mid - step / 2, mid + step / 2
            for m1, m2, c in [(lo, lo + step * ratio, TEAL), (lo + step * ratio, hi, PURPLE)]:
                if m2 > m1:
                    a.add_patch(Wedge((cx, cy), r, m1, m2, width=4.25, fc=c, ec="none"))
            x, y = np.cos(np.deg2rad(mid)), np.sin(np.deg2rad(mid))
            sg = np.sign(x)
            right = bool(sg > 0)
            a1 = cx + x * (r + 0.22)
            a2 = cy + y * (r + 0.22)
            shift = j if right else 16 - j
            y2 = 8.2 + ((h - 10.7) * (shift / (8 if right else 7)))
            x2 = cx + sg * (r + 1.0)
            a.plot([a1, x2], [a2, y2], lw=0.47, c="#435868")

            def fmt(n):
                if n >= 1e6:
                    return f"{n / 1e6:.2f}M"
                return f"{n / 1e3:.0f}k" if n >= 1e5 else f"{n / 1e3:.1f}k"

            label = {"No site": "Site missing", "Glands": "Salivary"}.get(site, site)
            txt = label + " " + fmt(t.profiles)
            a.text(x2 + sg * 0.61, y2, txt, ha="left" if right else "right", va="center", size=9)
        a.text(
            cx,
            cy - 2.1,
            "Airway, gut,\noral, skin" if i == 0 else "Other\nsamples",
            ha="center",
            va="center",
            weight="bold",
            linespacing=1.05,
        )
        a.text(cx, cy + 4.2, fmt(tab.loc[sites].profiles.sum()), ha="center", va="center")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--no-c", action="store_true")
    o = ap.parse_args()
    p = Page("F1", 247)
    p.dir = here
    drawa(p, 58)
    drawb(p, 58)
    if not o.no_c:
        localmaps(p, 0, 58, 183, 112)
    drawd(p, 170, 39)
    drawe(p, 209, 38)
    if o.preview:
        p.fig.savefig("test.png", dpi=170)
    else:
        p.save()
        import qa_pdf

        # F1 is the release folder itself; call the low-level QA per manifest.
        qa = here / "checks"
        stats = []
        errors = []
        ims = []

        def inspect(name, path, box, k, lev):
            _, issues, info, il = qa_pdf.scan(path, np.array(box) * qa_pdf.MM, k, lev)
            errors.extend(issues)
            stats.append(info)
            ims.extend(il)

        inspect("F1", here / "F1.pdf", [0, 0, p.w, p.h], None, list("ABCDE"))
        for k, box in p.rects.items():
            inspect("F1" + k, here / "panels" / ("F1" + k + ".pdf"), box, k, None)
        qa_pdf.table(
            qa / "files.tsv",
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
            stats,
        )
        qa_pdf.table(qa / "flags.tsv", ["doc", "level", "check", "details"], errors)
        qa_pdf.table(
            qa / "images.tsv", ["document", "image", "width_px", "height_px", "effective_dpi"], ims
        )
        print(errors[:10])


if __name__ == "__main__":
    main()
