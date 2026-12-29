from pathlib import Path
import os, pandas as pd, pymupdf as pdf
from display import expand
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from openpyxl import load_workbook
from openpyxl.formatting.rule import ColorScaleRule

P = Path(__file__).resolve().parent
H = P.parent
O = H / "release"
A = H.parent / "program_families/atlas"
os.chdir(H)
O.mkdir(exist_ok=True)


def read(k):
    return pd.read_table(P / (k + ".tsv"))


l = read("plate_index")
d = read("genes")
names = l.set_index("signature").name
f = read("families")
v = pd.read_table("program/pc_disease.tsv")


def book():
    dest = pdf.open()
    toc = []
    for j in range(18):
        with pdf.open("output/P%d/P%d.pdf" % (j, j)) as s:
            dest.insert_pdf(s)
        toc.append(
            [
                1,
                "Program discovery" if not j else "   /   ".join(l.iloc[(j - 1) * 5 : j * 5].short),
                j + 1,
            ]
        )
        if j:
            for name in l.iloc[(j - 1) * 5 : j * 5].name:
                toc.append([2, name, j + 1])
    pg = dest.new_page(width=595, height=842)
    toc.append([1, "How to read the atlas", 19])
    fonts = {}
    for fn, w in [("ARIAL", "Regular"), ("ARIALBD", "Bold")]:
        name = str(Path(os.getenv("HIMOHUB_ARIAL_DIR", H.parent / "fonts")) / (fn + ".TTF"))
        fonts[w] = pdf.Font(fontfile=name)
        pg.insert_font(fontname=w, fontfile=name)

    def text(x, y, txt, sz=10, b=False, w=516):
        sty = "Bold" if b else "Regular"
        ft = fonts[sty]
        out = ""
        for u in txt.split():
            if ft.text_length((out + " " + u).strip(), fontsize=sz) > w:
                pg.insert_text((x, y), out, fontname=sty, fontsize=sz)
                out = ""
                y += sz * 1.4
            out = (out + " " + u).strip()
        pg.insert_text((x, y), out, fontname=sty, fontsize=sz)
        return y + sz * 1.4

    y = text(39, 48, "How to read the program atlas", 16, True)
    for a, b in [
        (
            "A–D    Discovering local factors",
            "The reference atlas contains 23,031,807 named cells and nuclei. Program discovery used 2,950 donor identifiers from 43 projects in 40 source groups. We analyzed 48 cell and 5 nucleus strata separately. Within each stratum, a class or subtype qualified if 15 or more donors each provided at least 20 profiles and 10,000 mapped counts. In all, 24 classes and 155 subtypes qualified in one or more strata.",
        ),
        (
            "Selecting the rank and matching factors",
            "For each of 980 donor pseudobulk matrices we tested ranks 3–12 for classes or 2–8 for subtypes, capped at one third of training donors. We used 30 starts for each of 5,375 candidate ranks, 20% held-out reconstruction error, consensus similarity and a rank penalty. Factors with mean cosine similarity ≥0.80 entered matching. Each link required six shared top-30 genes, cosine ≥0.20 and BH q < 0.05 across 12,116,403 cross-source pairs. Louvain clustering used weights equal to overlap times squared cosine.",
        ),
        (
            "E–F    Voting for representative genes",
            "The example shows the ten leading genes of Interferon response. Each blue square is one source vote. Each source pooled its factors using reciprocal rank weights 1 / (12 + zero-based rank). Its top 30 genes each received one vote. Genes with two or more votes were ranked by vote count, then summed source rank weight, then gene symbol. The 85 programs contain 6–30 genes each, with 1,132 unique genes overall.",
        ),
        (
            "G–H    Testing recurrence",
            "Of 40 families with at least three sources, three sex-linked families were set aside. Scores were recalculated without votes from sources linked to the test disease. Ten of 3,034 eligible program and identity combinations met the directional test across at least two diagnoses and two sources (BH q < 0.05). Color shows −log10 q, capped at 6. M, monocytes and macrophages. M5, C1QA+ macrophages. M6, CDKN1C+ nonclassical monocytes.",
        ),
        (
            "Pages 2–18    Source support and cell localization",
            "Each panel shows the top six genes. Bars count source votes. For each gene, project-level mean expression was standardized across at least three classes with at least 30 measured profiles each. The z scores were averaged within source group, then across groups. Gray denotes fewer than two sources. The strip identifies cell classes. A name summarizes its gene set. Relative expression does not establish the site of origin or a causal function.",
        ),
    ]:
        y = text(39, y + 10, a, 11, True)
        y = text(39, y + 1, b)
    y = text(39, y + 10, "Cell classes", 11, True)
    items = read("key")
    lab = {
        "NK": "Natural killer",
        "DC": "Dendritic",
        "ILC": "Innate lymphoid",
        "MonoMac": "Monocytes / macrophages",
        "HSPC": "Blood stem / progenitor",
        "OPC": "Oligodendrocyte progenitor",
    }
    for i, (key, ab) in enumerate(items.values):
        x = 39 + 174 * (i // 11)
        h = y + 14 * (i % 11) + 2
        text(x, h, ab, 9, True)
        text(x + 34, h, lab.get(key, key), 9)
    assert h < 816, h
    dest.set_toc(toc)
    dest.set_metadata(
        {"title": "HiMOHub | Discovery and localization of 85 transcriptional programs"}
    )
    dest.subset_fonts()
    dest.save(O / "Program_atlas.pdf", garbage=4, deflate=True)
    dest.close()
    with pdf.open(O / "Program_atlas.pdf") as doc:
        assert len(doc) == 19
        for row in l.itertuples():
            t = doc[1 + row.Index // 5].get_text()
            assert row.name in t and all(g in t for g in row.representatives.split("|")), row.name
        for pg in doc:
            assert all(
                s["font"] in ("ArialMT", "Arial-BoldMT", "Arial Regular", "Arial Bold")
                and s["size"] >= 8.96
                for b in pg.get_text("dict")["blocks"]
                for z in b.get("lines", [])
                for s in z["spans"]
            )
    print("85 names and 510 displayed gene slots verified. Last baseline", h)


def workbook():
    from pandas import ExcelWriter

    def named(x):
        x = x.copy()
        for k in ("family", "signature", "program"):
            if k in x:
                if "name" not in x:
                    x.insert(0, "name", x[k].map(names))
                x = x.drop(columns=k)
        return x

    k = read("key")
    s = read("plate_index").merge(
        f[["family", "factors", "lineages", "subtypes", "main_lineage", "main_tissue", "sex_flag"]],
        left_on="signature",
        right_on="family",
    )
    s["test_status"] = s.apply(
        lambda w: "Sex linked"
        if w.sex_flag
        else "Two sources"
        if w.sources < 3
        else "Recurrent"
        if w.signature in set(v.query("q<0.05").program)
        else "Tested",
        axis=1,
    )
    z = pd.read_table(A / "membership.tsv", dtype={"dx": str})
    x = {
        k: read(k).set_index("lineage").T.rename_axis("gene").reset_index()
        for k in ["localization", "localization_n"]
    }
    summary = named(s)
    summary = summary[
        [
            "name",
            "plate",
            "representatives",
            "genes",
            "theme",
            "sources",
            "factors",
            "lineages",
            "subtypes",
            "test_status",
            "main_lineage",
            "main_tissue",
            "short",
        ]
    ]
    pages = {
        "Programs": summary,
        "Ranked genes": named(d),
        "Source votes": named(read("votes")),
        "Cell expression z": x["localization"],
        "Cell sources": x["localization_n"],
        "Recurrent effects": named(v.query("q<0.05")),
        "All recurrence tests": named(v),
        "Source factors": named(z.drop(columns=["weights"])),
        "Cell class key": k,
        "NMF ranks": read("ranks"),
        "Discovery": read("inventory"),
    }
    with ExcelWriter(O / "Program_catalog.xlsx", engine="openpyxl") as w:
        for key, b in pages.items():
            b.to_excel(w, sheet_name=key, index=False)
            sh = w.sheets[key]
            sh.freeze_panes = "B2"
            sh.auto_filter.ref = sh.dimensions
            sh.sheet_view.showGridLines = False
            for j, c in enumerate(b, 1):
                col = get_column_letter(j)
                sh.column_dimensions[col].width = {
                    "name": 48,
                    "representatives": 52,
                    "genes": 75,
                    "members": 75,
                    "project": 58,
                }.get(c, min(42, max(14, max(len(str(u)) for u in list(b[c].head(100)) + [c]) + 3)))
            for j, row in enumerate(sh.rows, 1):
                sh.row_dimensions[j].height = 26 if j == 1 else 62 if key == "Programs" else 18
                for cell in row:
                    if j == 1:
                        cell.fill = PatternFill("solid", fgColor="184860")
                        cell.font = Font(name="Arial", bold=True, color="FFFFFF")
                    elif j % 2 == 0:
                        cell.fill = PatternFill("solid", fgColor="EAF3FA")
                    if key == "Programs" and j > 1:
                        cell.alignment = Alignment(wrap_text=True, vertical="center")
            if key == "Cell expression z":
                sh.conditional_formatting.add(
                    "B2:AH1133",
                    ColorScaleRule(
                        start_type="num",
                        start_value=-2,
                        start_color="2A5E8B",
                        mid_type="num",
                        mid_value=0,
                        mid_color="FFFFFF",
                        end_type="num",
                        end_value=2,
                        end_color="B62732",
                    ),
                )
    w = load_workbook(O / "Program_catalog.xlsx", read_only=True)
    assert w["Programs"].max_row == 86 and w["Ranked genes"].max_row == 1371
    w.close()
    print("Program catalog", len(pages))


book()
workbook()
