"""Coverage panel from the published catalogue, retaining one registration per disease and assay group."""

import pandas as pd, os, fitz, numpy as np
from pathlib import Path
from matplotlib.colors import LinearSegmentedColormap as cmap, to_rgb
from openpyxl.styles import PatternFill, Font, Alignment
from openpyxl.utils import get_column_letter as letter

O = Path(__file__).resolve().parent
idx = Path(
    os.environ.get(
        "HIMO_TABLE4", O.parents[1] / "HiMOHub_step32/Submission/Supplementary_Table_4.xlsx"
    )
)
d = pd.read_excel(idx, sheet_name="Study index")
assert d.registration.nunique() == len(d) == 3151
d["disease"] = d.diseases.str.split(" | ", regex=False)
x = d.explode("disease", ignore_index=True)
assert not x.duplicated(["disease", "registration"]).any()
diseases = sorted(set(x.disease))
rules = {
    "sc/snRNA": (["sc/snRNA"], "Named atlas"),
    "Bulk RNA": (["Bulk RNA"], "Bulk expression"),
    "Microarray": (["Microarray"], "Bulk expression"),
    "Spatial RNA": (["Spatial RNA"], "Spatial maps"),
    "Proteins": (["Proteomics", "Protein panel"], "Feature matrix"),
    "Metabolites/lipids": (["Metabolomics", "Lipidomics"], "Feature matrix"),
    "DNA methylation": (["DNA methylation"], "Feature matrix"),
    "GWAS/QTLs": (["GWAS", "eQTL", "pQTL"], "Result tables"),
}
short = {
    "Crohn disease": "CD",
    "Rheumatoid arthritis": "RA",
    "COPD": "COPD",
    "Multiple sclerosis": "MS",
    "Systemic sclerosis": "SSc",
    "Psoriasis": "PsO",
    "Ulcerative colitis": "UC",
    "Periodontitis": "Perio",
    "Atopic dermatitis": "AD",
    "Sepsis": "Sepsis",
    "Systemic lupus erythematosus": "SLE",
    "Hidradenitis suppurativa": "HS",
}
g = []
for name, (assays, status) in rules.items():
    ok = x.assay.isin(assays) & (x.status == status)
    x.loc[ok, "panel_group"] = name
    g.append([name, " | ".join(assays), status, x[ok].registration.nunique()])
grid = (
    x.groupby(["disease", "panel_group"])
    .registration.nunique()
    .unstack()
    .reindex(index=diseases, columns=rules)
    .fillna(0)
    .astype(int)
)
grid = (
    grid.rename_axis(columns=None)
    .reset_index()
    .sort_values(["sc/snRNA", "disease"], ascending=[False, True])
    .reset_index(drop=True)
)
grid.insert(1, "label", grid.disease.map(short))
plotted = grid.query("`sc/snRNA`>=10").set_index("label").drop(columns="disease").T
assert len(plotted.columns) == 12 and not plotted.columns.isna().any()
print(plotted.to_string())
full = x.groupby(["disease", "assay"]).registration.nunique().unstack().fillna(0).astype(int)
assert len(full) == 59
fields = ["registration", "project", "disease", "assay", "status", "panel_group"]
guide = pd.DataFrame(
    {
        "Source": [
            "Input",
            "Unit",
            "Selection",
            "Scope",
            "Counts",
            "Verification",
            "Abbreviations",
        ],
        "Definition": [
            "Supplementary Table 4, Study index. The index has 3,151 unique registrations with 59 distinct disease labels.",
            "Each registration is counted once for each listed disease. A project can have multiple registrations. Registrations are not independent cohorts or donors.",
            "The panel includes every disease linked to at least 10 Named atlas registrations. Disease names break ties alphabetically.",
            "The eight selected groups use the exact assay and status combinations on the Rules sheet. For example, spatial coverage requires spatial maps.",
            "A zero denotes no registration meeting the stated criteria. Color is proportional to log(1 + count) across the whole display.",
            "Matches gives all disease-to-registration links, with empty panel_group for omitted combinations. All_registrations includes every assay and status.",
            "COPD denotes chronic obstructive pulmonary disease. All other abbreviations are expanded on the Eligible_counts sheet.",
        ],
    }
)
tabs = {
    "Panel_E": plotted.rename_axis("Assay").reset_index(),
    "Guide": guide,
    "Rules": pd.DataFrame(g, columns=["panel_group", "assays", "status", "unique_registrations"]),
    "Eligible_counts": grid,
    "All_registrations": full.reset_index(),
    "Matches": x[fields],
}
cm = cmap.from_list("counts", ["#F5F8FA", "#E6F1EC", "#AADDD3", "#78C4D4", "#6099C3"], N=500)


def col(n):
    return cm(np.log1p(n) / np.log1p(plotted.values.max()))[:3]


with pd.ExcelWriter(O / "E.xlsx", engine="openpyxl") as w:
    for tab, vals in tabs.items():
        vals.to_excel(w, sheet_name=tab, index=False)
        sh = w.sheets[tab]
        sh.freeze_panes = "B2"
        if tab != "Panel_E":
            sh.auto_filter.ref = sh.dimensions
        for c in sh[1]:
            c.fill = PatternFill("solid", fgColor="276D9F")
            c.font = Font(name="Arial", bold=True, color="FFFFFF")
        for j, h in enumerate(vals, 1):
            sh.column_dimensions[letter(j)].width = max(
                10, len(str(h)) + 4, vals[h].astype(str).map(len).max() + 3
            )
        if tab == "Guide":
            sh.column_dimensions["B"].width = 96
            for row in sh.iter_rows(min_row=2):
                row[1].alignment = Alignment(vertical="center", wrap_text=True)
                sh.row_dimensions[row[1].row].height = 36
        if tab == "Panel_E":
            for row in sh.iter_rows(min_row=2, min_col=2):
                for c in row:
                    c.fill = PatternFill(
                        "solid", fgColor="".join(f"{round(j * 255):02X}" for j in col(c.value))
                    )
                    c.alignment = Alignment(horizontal="center", vertical="center")
W = 183 * 72 / 25.4
H = 114
fdir = Path(os.environ["ARIAL_DIR"])
f = [fitz.Font(fontfile=str(fdir / ("ARIAL" + s + ".TTF"))) for s in ["", "BD"]]
assert all("Arial" in a.name for a in f) and f[1].is_bold and not f[0].is_bold
doc = fitz.open()
p = doc.new_page(width=W, height=H)
tw = fitz.TextWriter(p.rect)


def label(x, y, s, size, bold=False, align=0.5):
    s = str(s)
    font = f[int(bold)]
    length = font.text_length(s, fontsize=size)
    x -= length * align
    assert x >= 0 and x + length <= W, (x, s)
    tw.append((x, y), s, font=font, fontsize=size)
    return length


label(1, 13, "E", 14, True, 0)
x0, y0 = 84, 14
dx = (W - x0 - 1) / 12
dy = (H - y0 - 0.5) / 8
for j, ab in enumerate(plotted):
    xx = x0 + dx * j
    assert label(xx + dx / 2, 10.9, ab, 9.6, True) < dx - 2
for i, group in enumerate(plotted.index):
    yy = y0 + dy * i
    label(x0 - 5, yy + dy / 2 + 3.35, group, 9.5, False, 1)
    for j, n in enumerate(plotted.loc[group]):
        xx = x0 + dx * j
        p.draw_rect(
            fitz.Rect(xx + 0.5, yy + 0.45, xx + dx - 0.5, yy + dy - 0.45),
            color=None,
            fill=col(n),
            width=0,
        )
        label(xx + dx / 2, yy + dy / 2 + 3.3, n, 9.5, False)
tw.write_text(p, color=(0, 0, 0))
doc.save(O / "E.pdf", deflate=True, garbage=4)
pdf = fitz.open(O / "E.pdf")
page = pdf[0]
page.get_pixmap(matrix=fitz.Matrix(3, 3)).save(O / "E.png")
assert all("Arial" in a[3] for a in page.get_fonts())
assert len(page.get_text("words")) >= 117
