"""Release 27. New aggregate tables and the complete 646-table release 26 archive."""

import csv
import json
import math
import re
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.hyperlink import Hyperlink

W = Path(__file__).resolve().parents[1]
PREVIOUS = W.parent / "epithelial_states"
THEMES = {
    k: (W / "output" / k / "Legend.md").read_text().splitlines()[0].strip("# ")
    for k in ("F3", "S76", "S77", "S78", "S79")
}
COLORS = dict(zip(THEMES, ["18577E", "316A61", "804A2D", "664780", "451E50", "1E5064"]))
FORBIDDEN = re.compile(
    r"^(?:(?:patient|donor|subject|person|participant|sample|individual)(?:[_ ]?(?:id|code|key))?"
    r"|(?:bar_?code|full_name|dob|mrn|address|patient_name|sample_name|gsm|srr)"
    r"|(?:specimen|cell|library|slide|section|biopsy)[_ ]?(?:id|code|key|uid))$",
    re.I,
)
IDENTIFIERS = re.compile(
    r"\b(?:GSM\d{4,}|SRR\d{4,}|[ACGT]{16,}-\d|(?:donor|patient|sample|subject|participant)[-_: ]*\d{1,5})\b"
    r"|/home/|/storage/|[a-z0-9._-]+@[a-z0-9.-]+\.[a-z]{2,}",
    re.I,
)
BODY = Font(name="Arial", size=10, color="000000")
HEADER = Font(name="Arial", bold=True, color="FFFFFF", size=11)
LINK = Font(name="Arial", bold=True, color="1C5784", size=10, underline="single")
STRIPE = PatternFill("solid", fgColor="ECF3F9")


def records(path):
    frame = pd.read_table(
        path,
        dtype={"path": str, "disease": str, "source": str, "project": str, "idx": str},
        keep_default_na=False,
        na_values=["", "NA", "NaN", "nan"],
        float_precision="round_trip",
    )
    for key in ("p", "q"):
        if key in frame:
            assert frame[key].dropna().between(0, 1).all(), (path, key)
    return frame.astype(object).where(frame.notna(), None).to_dict("records")


def current():
    files = []
    for folder in ("core27", "airspace27", "return27"):
        for path in (W / folder / "public").glob("*.tsv"):
            assert path.resolve() == path
            if folder == "core27":
                term = path.stem.removeprefix("Source27_")
                if term == "focus":
                    supp = "F3"
                elif term in [
                    "paired",
                    "coverage",
                    "leaders",
                    "within",
                    "bulk",
                    "bulk_genes",
                    "bulk_effects",
                    "fixed",
                    "permutation",
                    "shifts",
                ]:
                    supp = "S77"
                else:
                    supp = "S76"
            else:
                supp = {"airspace27": "S78", "return27": "S79"}[folder]
            files.append((supp, path))
    assert len({p.stem for _, p in files}) == len(files)
    for supp, path in sorted(files, key=lambda x: (x[0], x[1].stem)):
        name = path.stem[0].upper() + path.stem[1:].replace("_", " ")
        yield supp, supp, THEMES[supp], name, "27", str(path.relative_to(W)), records(path)


def archive():
    with (PREVIOUS / "release/Results_index_26.tsv").open() as f:
        idx = list(csv.reader(f, delimiter="\t"))[1:]
    old = load_workbook(PREVIOUS / "release/Results_26.xlsx", read_only=True)
    assert len(idx) == len(old.sheetnames) - 1 == 646
    try:
        for fig, supp, theme, name, n, v, key, path in idx:
            sheet = old[key]
            it = iter(sheet.values)
            head = next(it)
            rows = [dict(zip(head, row, strict=True)) for row in it]
            assert len(rows) == int(n), (key, n, len(rows))
            if v.startswith("26"):
                path = "epithelial_states/" + path
                v = v + " (archive)"
            yield fig, supp, theme, name, v, path, rows
    finally:
        old.close()


def style(sheet, color):
    sheet.freeze_panes = "B2"
    sheet.sheet_view.showGridLines = False
    sheet.sheet_properties.tabColor = color
    fill = PatternFill("solid", fgColor=color)
    for j, column in enumerate(sheet.columns, 1):
        head = column[0]
        head.font = HEADER
        head.fill = fill
        width = max(len(str(head.value)) + 6, 12)
        for cell in column[1:]:
            val = cell.value
            if isinstance(val, float):
                assert math.isfinite(val)
                cell.number_format = (
                    "0.000E+00" if 0 < abs(val) < 0.001 or abs(val) >= 1e9 else "0.0000"
                )
                width = max(width, 16)
            elif val is not None:
                width = max(width, len(str(val)) + 4)
            cell.font = LINK if cell.hyperlink else BODY
            if cell.row % 2 == 0:
                cell.fill = STRIPE
            if cell.data_type in {"f", "e"}:
                cell.data_type = "s"
        sheet.column_dimensions[get_column_letter(j)].width = min(
            width, 82 if sheet.title == "Results" else 54
        )
    sheet.row_dimensions[1].height = 24
    sheet.auto_filter.ref = sheet.dimensions


def build(tmp):
    wb = Workbook()
    wb.properties.title = "HiMOHub 27 · Figure results"
    toc = wb.active
    toc.title = "Results"
    toc.append(
        [
            "Figure",
            "Supplement",
            "Question",
            "Table",
            "Records",
            "Release",
            "Worksheet",
            "Source table",
        ]
    )
    seen = {}
    entries = list(current())
    print(len(entries), "new tables,", sum(len(t[-1]) for t in entries), "rows", flush=True)
    entries.extend(archive())
    for j, (fig, supp, theme, name, v, path, rows) in enumerate(entries, 1):
        assert rows, name
        keys = list(rows[0])
        assert not any(FORBIDDEN.fullmatch(k) for k in keys), (name, keys)
        title = re.sub(r"[\\/*?:\[\]]", " ", f"{j:03d} {fig} {name}")[:31].rstrip(" '")
        sheet = wb.create_sheet(title)
        sheet.append(keys)
        for record in rows:
            assert record.keys() == rows[0].keys(), (fig, name)
            row = [
                json.dumps(record[k], ensure_ascii=False)
                if isinstance(record[k], (dict, list))
                else record[k]
                for k in keys
            ]
            for val in row:
                if isinstance(val, str):
                    assert len(val) < 32768 and not IDENTIFIERS.search(val), (
                        fig,
                        name,
                        "identifier or oversized value",
                    )
            sheet.append(row)
        toc.append([fig, supp, theme, name, len(rows), v, title, path])
        i = toc.max_row
        c = toc.cell(i, 4)
        c.hyperlink = Hyperlink(
            ref=c.coordinate, location="'" + sheet.title.replace("'", "''") + "'!A1"
        )
        sheet["A1"].hyperlink = Hyperlink(ref="A1", location=f"'Results'!D{i}")
        style(sheet, COLORS.get(supp, "294E76"))
        seen[title] = (fig, name, len(rows), len(keys))
    style(toc, "14355B")
    toc.freeze_panes = "C2"
    path = tmp / "Results_27.xlsx"
    index = tmp / "Results_index_27.tsv"
    with index.open("w", newline="", encoding="utf-8") as fp:
        csv.writer(fp, delimiter="\t", lineterminator="\n").writerows(toc.values)
    wb.save(path)
    wb.close()
    check = load_workbook(path, read_only=True)
    assert check.sheetnames == ["Results", *seen]
    for row, (name, (tag, key, n, ncol)) in zip(
        check["Results"].iter_rows(min_row=2, values_only=True), seen.items(), strict=True
    ):
        assert (row[0], row[3], row[4], row[6]) == (tag, key, n, name)
        assert (check[name].max_row, check[name].max_column) == (n + 1, ncol)
    check.close()
    with ZipFile(path) as arc:
        assert arc.testzip() is None
        first = arc.read("xl/worksheets/sheet1.xml")
        assert first.count(b"<hyperlink ") == len(seen)
        for idx in range(2, len(seen) + 2):
            xml = arc.read(f"xl/worksheets/sheet{idx}.xml")
            assert b"<f>" not in xml and f"'Results'!D{idx}".encode() in xml
    dest = W / "release"
    assert not any((dest / p.name).is_symlink() for p in (path, index))
    for p in (path, index):
        p.replace(dest / p.name)
    print(
        "Validated",
        len(seen),
        "tables and",
        sum(t[2] for t in seen.values()),
        "rows including archived figure links.",
    )


if __name__ == "__main__":
    with TemporaryDirectory(dir=W / "review") as out:
        build(Path(out))
