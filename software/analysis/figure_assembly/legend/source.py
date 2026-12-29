from pathlib import Path
import os, sys, re, pandas as pd, numpy as np, pymupdf as fitz

W = Path(os.environ.get("HIMO_FIGURE_SOURCES", Path(__file__).resolve().parents[2] / "figure_sources"))
import openpyxl as o
from zipfile import ZipFile
from lxml import etree as e


def xname(i):
    return W / "Submission/Source_Data" / ({8: "EDFig1", 19: "SupFig2"}[i] + ".xlsx")


def xs(i, k=0, g=False):
    with ZipFile(xname(i)) as z:
        tit = [
            s.get("name") for s in e.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        ]
        if not k:
            return tit
        if isinstance(k, str):
            k = tit.index(k) + 1
        R = e.fromstring(
            z.read("xl/worksheets/sheet" + str(k) + ".xml"), parser=e.XMLParser(huge_tree=True)
        )
        rows = []
        for r in R.findall(".//{*}row"):
            row = {}
            for c in r.findall("{*}c"):
                v = c.findtext("{*}v") or c.findtext("{*}is/{*}t")
                if v is not None:
                    row[re.sub(r"\d+", "", c.get("r"))] = v
            if row:
                rows.append(row)
        df = pd.DataFrame(rows)
        if not g:
            df.columns = df.iloc[0]
            df = df.iloc[1:].reset_index(drop=True)
        return df
