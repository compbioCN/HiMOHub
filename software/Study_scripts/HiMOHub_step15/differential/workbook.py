from design import *
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter


def add(out, name, t):
    assert not any("donor" == k or k.startswith("patient_") for k in t.columns)
    t.to_excel(out, index=False, sheet_name=name)
    s = out.sheets[name]
    s.freeze_panes = "B2"
    s.auto_filter.ref = s.dimensions
    s.sheet_view.showGridLines = False
    s.row_dimensions[1].height = 26
    for i, k in enumerate(t.columns, 1):
        col = get_column_letter(i)
        s.column_dimensions[col].width = max(
            13, min(55, max(len(k) + 3, int(t[k].astype(str).str.len().max() + 2)))
        )
        for j, c in enumerate(s[col]):
            assert c.data_type != "f"
            if j == 0:
                c.fill = PatternFill("solid", fgColor="152449")
                c.font = Font(name="Arial", size=11, bold=True, color="FFFFFF")
            elif c.value is not None:
                c.font = Font(name="Arial", size=10, color="0C1845")
                val = c.value
                if isinstance(val, float):
                    c.number_format = "0.0000" if abs(val) >= 0.0001 else "0.00E+00"
                hot = (
                    isinstance(val, (int, float))
                    and (k == "q" or k.startswith("q_"))
                    and val < 0.05
                )
                c.fill = PatternFill(
                    "solid", fgColor="A7E5D7" if hot else "EEF5F8" if j % 2 else "FFFFFF"
                )


with pd.ExcelWriter("F11_and_donor_contrasts.xlsx", engine="openpyxl") as out:
    for name, f in [
        ("F11A and B", "F11_sources"),
        ("F11C", "balance"),
        ("F11D", "paired_diagnosis"),
        ("F11D tests", "paired_tests"),
        ("F11E", "projection_summary"),
        ("F11E sources", "projection_source"),
        ("F11F", "F11_sites"),
        ("F11G and H", "resolution"),
        ("Treatment changes", "tx_tests"),
        ("Segment adjustment", "tx_context"),
        ("Count offsets", "balance_offsets"),
        ("Per source ratios", "balance_source"),
        ("Project coverage", "status"),
        ("Donor comparisons", "contrasts"),
        ("Cell proportions", "proportions"),
        ("Expression models", "models"),
        ("Legends", "panels"),
        ("Tests", "stats"),
    ]:
        t = pd.read_table(f + ".tsv", dtype={"dx": str, "idx": str}, keep_default_na=False)
        add(out, name, t)
