from pathlib import Path
import re, ast, json, sys, os
import pandas as pd
import numpy as np
from scipy import stats
from openpyxl import Workbook, load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter as col

w = Path(__file__).resolve().parent
r = w.parents[1]
dest = w / "source"
dest.mkdir(exist_ok=True)


x = r / "cellular_landscape"
b = r / "response_endotypes"
d = x / "design/public"
u = x / "programs/public"
l = x / "landscape"
a = r / "program_families" / "atlas"
rep = r / "reference_atlas" / "report"
m = b / "modules28/public"
g = b / "endotypes28/public"


def rd(path):
    return pd.read_table(path, dtype={"dx": str})


def get(path, name):
    if path == m:
        name = "Module28_" + name
    if path == g:
        name = "Gradient28_" + name
    return rd(path / (name + ".tsv"))


def eq(y, z, tol=1.0e-7):
    np.testing.assert_allclose(y, z, atol=1e-12, rtol=tol, equal_nan=True)


def bh(df, p="p", q="q"):
    test = df[p].notna()
    eq(stats.false_discovery_control(df.loc[test, p].values), df.loc[test, q].values, 1e-6)


def ttest(v, t, e, ci=("lo", "hi")):
    v = np.asarray(v, dtype=float)
    est = v.mean()
    std = v.std(ddof=1) / np.sqrt(len(v))
    half = stats.t.ppf(0.975, len(v) - 1) * std
    eq(
        [est, est - half, est + half, 2 * stats.t.sf(abs(est / std), len(v) - 1)],
        [t[e], t[ci[0]], t[ci[1]], t["p"]],
        1e-5,
    )


def names_in(path, key):
    tree = ast.parse(path.read_text())
    for n in ast.walk(tree):
        if (
            isinstance(n, ast.Assign)
            and isinstance(n.targets[0], ast.Name)
            and n.targets[0].id == key
        ):
            return ast.literal_eval(n.value)
    raise KeyError(key)


def loc(p):
    return str(Path(p).relative_to(r)) if isinstance(p, Path) else str(p)


class WorkbookData:
    def __init__(self, i):
        self.num = i
        self.audit = []
        self.data = []
        self.index = []

    def add(self, panel, sheet, df, source, desc):
        assert len(sheet) < 32 and not df.empty, sheet
        self.index.append((panel, sheet, len(df), desc, loc(source)))
        self.data.append((sheet, df.copy()))

    def raw(self, panel, title, path, key, desc, df=None):
        full = path / (
            ("Module28_" if path == m else "Gradient28_" if path == g else "") + key + ".tsv"
        )
        self.add(panel, title, rd(full) if df is None else df, full, desc)

    def check(self, panel, scope, test, n, pq, source, note):
        self.audit.append([f"F{self.num}", panel, scope, test, n, pq, source, note])

    def write(self):
        h = pd.DataFrame(
            self.index,
            columns=[
                "Panel",
                "Worksheet",
                "Rows",
                "What the values represent",
                "Source in the analysis archive",
            ],
        )
        v = pd.DataFrame(self.audit, columns="figure panel scope test n p_or_q source note".split())
        v.to_csv(w / f"audit{self.num}.tsv", index=False, sep="\t")
        book = Workbook(write_only=True)
        book.properties.title = f"HiMOHub | Source data for Figure {self.num}"
        book.properties.creator = "HiMOHub"
        f = Font(name="Arial", size=11, color="000000")
        hf = Font(name="Arial", size=11, bold=True, color="000000")
        blue = PatternFill("solid", fgColor="CDE2EF")
        green = PatternFill("solid", fgColor="C4E3DB")
        wrap = Alignment(vertical="center", wrap_text=True)
        base = Alignment(vertical="center")

        def sheet(name, frame):
            x = book.create_sheet(name)
            x.freeze_panes = "B2"
            x.auto_filter.ref = f"A1:{col(len(frame.columns))}{len(frame) + 1}"
            large = name in ("Index", "Panel audit")
            x.sheet_properties.pageSetUpPr.fitToPage = True
            x.sheet_properties.tabColor = "276D9F" if large else "60A897"
            for i, title in enumerate(frame.columns):
                if large:
                    width = (
                        [11, 28, 11, 70, 60]
                        if name == "Index"
                        else [10, 10, 30, 47, 46, 53, 45, 50]
                    )[i]
                else:
                    width = max(
                        12,
                        len(str(title)) + 3,
                        min(52, max(frame[title].iloc[:120].astype(str).str.len()) + 2),
                        20 if frame[title].dtype.kind == "f" else 0,
                    )
                x.column_dimensions[col(i + 1)].width = width
            x.row_dimensions[1].height = 26
            cells = []
            for title in frame.columns:
                item = WriteOnlyCell(x, value=str(title))
                item.fill = blue if large else green
                item.font = hf
                item.alignment = base
                cells.append(item)
            x.append(cells)
            proba = [
                str(k).lower()
                in (
                    "p",
                    "q",
                    "pval",
                    "weakest_p",
                    "weakest_q",
                    "p_shuffle",
                    "q_shuffle",
                    "bulk_pan_q",
                    "dx_up",
                    "dx_down",
                    "up",
                    "down",
                    "block_up",
                    "block_down",
                    "anatomy_up",
                    "anatomy_down",
                    "system_up",
                    "system_down",
                )
                for k in frame.columns
            ]
            for j, row in enumerate(frame.itertuples(index=False, name=None), 2):
                cells = []
                if large:
                    x.row_dimensions[j].height = 73 if name == "Index" else 108
                for i, y in enumerate(row):
                    if pd.isna(y):
                        cells.append(None)
                        continue
                    if isinstance(y, np.generic):
                        y = y.item()
                    item = WriteOnlyCell(x, value=y)
                    if isinstance(y, str):
                        item.data_type = "s"
                    item.font = f
                    if large:
                        item.alignment = wrap
                    if isinstance(y, float):
                        item.number_format = (
                            "0.0000000000E+00"
                            if proba[i] or 0 < abs(y) < 0.0001
                            else "0.0000000000"
                        )
                    cells.append(item)
                x.append(cells)

        sheet("Index", h)
        sheet("Panel audit", v)
        for name, df in self.data:
            sheet(name, df)
        file = dest / f"Fig{self.num}.xlsx"
        book.save(file)
        a = load_workbook(file, read_only=True)
        assert len(a.sheetnames) == len(self.data) + 2
        a.close()
        print(file, len(self.data), sum(len(df) for _, df in self.data), flush=True)
