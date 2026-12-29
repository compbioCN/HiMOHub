"""Package only the two published tissue ratios. No figure or workbook is served."""

from pathlib import Path
import os, json, openpyxl

here = Path(__file__).resolve().parent
book = openpyxl.load_workbook(
    os.environ["HIMOHUB_PROTEIN_WORKBOOK"], read_only=True, data_only=True
)
it = book["A protein ratios"].values
fields = next(it)
values = {}
for entry in it:
    row = dict(zip(fields, entry))
    assert row["skin_fc"] > 0 and row["gut_fc"] > 0 and row["gene"] not in values
    values[row["gene"]] = {
        k: row[k]
        for k in (
            "skin_fc",
            "gut_fc",
            "skin_screen",
            "gut_author_hit",
            "skin_extra_BH",
            "skin_in_S2",
        )
    }
assert len(values) == 498
(here / "tissue_protein.json").write_text(
    json.dumps(values, allow_nan=False, separators=(",", ":"))
)
