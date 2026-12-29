"""Create the intermediate regulatory workbook from locally generated cross-tissue tables."""

from pathlib import Path
import os
import pandas as pd

root = Path(os.environ.get("HIMO_STUDY_ROOT", Path(__file__).resolve().parents[2]))
reg = root / "cross_tissue/regulation"


def read(name):
    return pd.read_table(reg / name)


atlas = Path("response_endotypes/modules28/public/Module28_atlas.tsv")
mod = pd.read_table(
    root / atlas
    if (root / atlas).exists()
    else Path(__file__).resolve().parents[3] / "Cross_tissue_analysis" / atlas
).set_index("signature")
assert len(mod) == 85
names = mod.program_name.to_dict()
core = ["PF004", "PF011"]
a = read("atac_scores.tsv")
a = a[a.job.isin(["scATAC_243917_myeloid", "scATAC_243917_Tcell"])][
    ["donor", "sample", "job", "PF004", "PF011"]
].rename(columns=names)
b = read("lineage_difference.tsv")[["donor", "comparator", "PF004", "PF011", "interaction"]].rename(
    columns=names
)
c = (
    read("interaction_candidates.tsv")
    .query("variant=='chr11:116189630:G:A' & term=='ses_inflamed'")
    .copy()
)
c["lo"] = c.effect - 1.96 * c.se
c["hi"] = c.effect + 1.96 * c.se
d = read("coloc_candidates.tsv").query("strict_support==1")
d = d.loc[d.groupby(["gene", "trait"]).h4.idxmax()].sort_values(["gene", "trait"])
z = read("lineage_effect.tsv")
with pd.ExcelWriter(reg / "Source_data_Regulation.xlsx", engine="openpyxl") as w:
    for label, t in [
        ("A paired scores", a),
        ("A statistics", z[z.signature.isin(core) & z.comparator.eq("Tcell")]),
        ("B paired differences", b),
        ("B statistics", z[z.signature.eq("interaction")]),
        ("C interactions", c),
        ("D max H4", d),
        ("D qualifying contexts", read("coloc_candidates.tsv").query("strict_support==1")),
    ]:
        t.to_excel(w, index=False, sheet_name=label)
        s = w.sheets[label]
        s.freeze_panes = "B2"
        s.auto_filter.ref = s.dimensions
        for j in s.columns:
            s.column_dimensions[j[0].column_letter].width = min(
                54, max(17, max(len(str(v.value)) for v in j) + 3)
            )
