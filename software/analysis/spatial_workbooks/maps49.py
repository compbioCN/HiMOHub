from pathlib import Path
import os
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment

root = Path(__file__).resolve().parent
fields = Path(os.environ.get("HIMO_STUDY_ROOT", root.parent)) / "spatial_workbooks/spatial"


def csv(f):
    return pd.read_table(fields / f"{f}.tsv")


path = root / "release/Submission/Source_Data/Fig7.xlsx"
w = load_workbook(path)
assert "D paired skin" in w.sheetnames


def add(n, d, idx=None):
    if n in w.sheetnames:
        del w[n]
    s = w.create_sheet(n, index=idx)
    s.append(list(d.columns))
    for row in d.itertuples(index=False, name=None):
        s.append(row)
    for c in s[1]:
        c.font = Font(name="Arial", size=11, bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="184D70")
        s.column_dimensions[c.column_letter].width = min(
            57, max(12, len(c.value) + 4, max(d[c.value].astype(str).str.len()) + 2)
        )
    s.freeze_panes = "G2" if n in ["E skin field", "F UC field"] else "B2"
    s.auto_filter.ref = s.dimensions
    s.sheet_view.showGridLines = False
    s.row_dimensions[1].height = 22


c = csv("cells")
for i, (n, p) in enumerate(zip(["E skin field", "F UC field"], ["GSE314158", "GSE283625"])):
    part = c[c.project == p]
    assert len(part) == [988, 2459][i]
    add(n, part, w.sheetnames.index("G allocation") + i * 0)
for name, f in zip(
    ["EF source", "EF candidates", "EF fields"], ["selected", "specimens", "fields"]
):
    add(name, csv(f))
add(
    "EF map guide",
    pd.DataFrame(
        [
            (f"Section {j + 1}", t)
            for j, t in enumerate(
                (Path(__file__).resolve().parent / "spatial/README.md")
                .read_text()
                .rstrip()
                .split("## Files")[0]
                .split("\n\n")[1:]
            )
            if t
        ],
        columns=["Item", "Information"],
    ),
)
s = w["EF map guide"]
s.column_dimensions["B"].width = 108
for row in range(2, s.max_row + 1):
    s.cell(row, 2).alignment = Alignment(wrap_text=True, vertical="center")
    s.row_dimensions[row].height = 124
w["Index"]["C9"] = 988
w["Index"]["C10"] = 2459
s = w["Index"]
from copy import copy

for tab, desc in [
    (
        "EF source",
        "Accessions, calibration, gate medians, file checksums and cell totals for the two displayed fields.",
    ),
    (
        "EF candidates",
        "All eligible specimens used to select the two representative tissue fields.",
    ),
    ("EF fields", "Cell and transcript counts by field and antibody gate in candidate tissues."),
    ("EF map guide", "Field selection, coordinates and definitions."),
]:
    r = next((c.row for c in s["B"] if c.value == tab), s.max_row + 1)
    for j, t in enumerate(["E,F", tab, w[tab].max_row - 1, desc], 1):
        cell = s.cell(r, j, t)
        cell._style = copy(s.cell(8, j)._style)
    s.row_dimensions[r].height = 39
s.auto_filter.ref = s.dimensions
s.print_area = s.dimensions
w._sheets.sort(
    key=lambda sh: (["Index", "Panel audit"] + [x.value for x in s["B"][1:]]).index(sh.title)
    if sh.title not in ("Index", "Panel audit")
    else ["Index", "Panel audit"].index(sh.title)
)
w.save(path)
print(w.sheetnames)
