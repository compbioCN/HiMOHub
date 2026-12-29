from common import *
import pandas as pd
from openpyxl.styles import PatternFill, Font
from openpyxl.utils import get_column_letter

project = {r["id"]: r["project"] for r in studies}


def inp(p):
    t = pd.read_table(HERE / p, dtype={"code": str}, keep_default_na=False)
    if "id" in t and "project" not in t:
        t.insert(0, "project", t.id.map(project))
    return t


A = inp("meta_input.tsv.gz")
A = A[(A.cluster == "T") & (A.tf == "STAT1")].copy()
B = inp("validation_all.tsv")
for df in [A, B]:
    df["g_lo"] = df.g - 1.96 * np.sqrt(df.var_g)
    df["g_hi"] = df.g + 1.96 * np.sqrt(df.var_g)
A.to_csv(HERE / "STAT1" / "discovery.tsv", index=False, sep="\t", float_format="%.10g")
B.to_csv(HERE / "STAT1" / "extension.tsv", index=False, sep="\t", float_format="%.10g")
tabs = {
    "A Discovery": A,
    "B Extension": B,
    "B Summary": inp("validation_result.tsv"),
    "C Refit": inp("retest_summary.tsv"),
    "C By disease": inp("retest_results.tsv"),
    "D Subsets": inp("t_cell_subsets.tsv"),
    "Screen": inp("mean_shifts.tsv"),
    "Sources": inp("donor_models.tsv"),
    "Common targets": pd.DataFrame(
        dict(gene=sorted((HERE / "common_targets.txt").read_text().splitlines()))
    ),
    "Analysis coverage": inp("audit.tsv"),
}
with pd.ExcelWriter(HERE / "STAT1" / "STAT1.xlsx", engine="openpyxl") as f:
    for n, t in tabs.items():
        t.to_excel(f, sheet_name=n, index=False)
        sh = f.sheets[n]
        sh.freeze_panes = "B2"
        sh.auto_filter.ref = sh.dimensions
        for i, c in enumerate(t.columns, 1):
            col = get_column_letter(i)
            sh.column_dimensions[col].width = min(
                50, max(14, len(str(c)) + 3, t[c].astype(str).str.len().max() + 3)
            )
            x = sh.cell(1, i)
            x.font = Font(name="Arial", bold=True, color="FFFFFF")
            x.fill = PatternFill("solid", fgColor="243856")
            if t[c].dtype.kind == "f":
                fmt = "0.000E+00" if c in ["q", "p", "q_all"] else "0.000"
                for row in sh[col][1:]:
                    row.number_format = fmt
