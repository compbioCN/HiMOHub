from design import *
import zipfile

R = D / "supplement"
p = pd.read_table(R / "plans.tsv").rename(columns={"key": "cid"})
b = pd.read_table(R / "balance.tsv")
s = pd.read_table(R / "abundance.tsv")
a = pd.read_table(R / "extra_de.tsv")
sel = b.merge(p, on=["case", "cid", "n_case", "n_ref"], validate="1:1")
sel["pass_original_T_screen"] = [
    int(min(t.n_case, t.n_ref) >= 5 and set(["T.09", "T.13"]) <= set(s[s.cid.eq(t.cid)].cluster))
    for t in sel.itertuples()
]
sel = sel[
    [
        "project",
        "case",
        "ref",
        "tissue",
        "n_case",
        "n_ref",
        "Treg",
        "MAIT",
        "delta",
        "lo",
        "hi",
        "p",
        "q",
        "pass_original_T_screen",
    ]
]
sel = sel.rename(
    columns={
        "Treg": "Treg_profiles",
        "MAIT": "MAITlike_profiles",
        "delta": "case_minus_ref_log2_ratio",
    }
)
write(sel, R / "GEO_holdout.tsv")
a["population"] = a.cluster.map(label)
a["level"] = a.cluster.map(level)
a = a.merge(p[["cid", "project", "case", "ref", "tissue"]], on="cid", validate="m:1")
s = s.merge(p[["cid", "project", "case", "ref", "tissue"]], on="cid", validate="m:1")
write(a, R / "GEO_models.tsv")
write(s, R / "GEO_composition.tsv")
for rec in a.itertuples():
    counts = pd.read_table(R / "matrices" / rec.cid / (rec.cluster + ".donors"))
    assert (
        counts.donor.is_unique
        and counts.group.eq(1).sum() == rec.n_case
        and counts.group.eq(0).sum() == rec.n_ref
    )
    t = pd.read_table(R / "tests" / (rec.key + ".de.tsv.gz"), keep_default_na=False)
    assert t.gene.is_unique and len(t) == rec.genes and t["adj.P.Val"].lt(0.05).sum() == rec.hits
    assert np.allclose(stats.false_discovery_control(t["P.Value"].values), t["adj.P.Val"].values)
with pd.ExcelWriter(R / "GEO_holdout.xlsx", engine="openpyxl") as writer:
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter

    for name, tab in [
        ("Treg and MAIT-like", sel),
        ("Study scope", p),
        ("Proportions", s),
        ("Models", a),
    ]:
        tab.to_excel(writer, sheet_name=name, index=False)
        w = writer.sheets[name]
        w.freeze_panes = "B2"
        w.auto_filter.ref = w.dimensions
        for j, k in enumerate(tab.columns, 1):
            l = get_column_letter(j)
            w.column_dimensions[l].width = min(
                56, max(len(k) + 3, tab[k].astype(str).str.len().max() + 3)
            )
            for n, c in enumerate(w[l]):
                c.font = Font(name="Arial", bold=not n, color="FFFFFF" if n == 0 else "0B1843")
                c.fill = PatternFill(
                    "solid",
                    fgColor="142758"
                    if n == 0
                    else "D8F5EC"
                    if k == "q" and c.value < 0.05
                    else "E9F1FB"
                    if n % 2
                    else "FFFFFF",
                )
                if isinstance(c.value, float):
                    c.number_format = "0.0000" if abs(c.value) >= 0.0001 else "0.000E+00"
with zipfile.ZipFile(R / "GEO_holdout.zip", "w", zipfile.ZIP_DEFLATED) as z:
    for f in [
        R / "GEO_holdout.tsv",
        R / "GEO_holdout.xlsx",
        R / "GEO_models.tsv",
        R / "GEO_composition.tsv",
        R / "README.md",
        *sorted((R / "tests").glob("*.de.tsv.gz")),
    ]:
        z.write(f, "GEO_holdout/" + str(f.relative_to(R)))
with zipfile.ZipFile(R / "GEO_holdout.zip") as z:
    assert z.testzip() is None
print(sel.to_string(index=False))
