"""Assess multiplicity using exact source lead IDs within each trait."""

from support import *

t = load("genes80").query('model=="main"')
rows = []
for h in [0.8, 0.85, 0.9, 0.95, 0.99]:
    for strict in [0, 1]:
        v = t[(t.h4 >= h) & (t.strict_support >= strict)]
        for (trait, lead), d in v.groupby(["trait", "gwas_lead"]):
            assert not d.ensembl.isna().any() and not d.context.isna().any()
            n = d.ensembl.nunique()
            k = d.groupby("cell_class").ensembl.nunique().max()
            c = d.groupby("context").ensembl.nunique().max()
            j = d.groupby("context").ensembl.nunique().gt(1).sum()
            rows.append([trait, lead, h, strict, n, k, c, j, d.context.nunique(), d.gene.nunique()])
l = pd.DataFrame(
    rows,
    columns=[
        "trait",
        "lead",
        "h",
        "strict",
        "genes",
        "same_class",
        "same_context",
        "multi_contexts",
        "all_contexts",
        "names",
    ],
)
save(l, "genetic_resolution")
cols = ["genes", "same_class", "same_context", "names"]
z = (
    l.groupby(["trait", "h", "strict"])
    .apply(
        lambda d: pd.Series(
            {
                "n": len(d),
                **{c: d[c].gt(1).sum() for c in cols},
                "ct": d.all_contexts.sum(),
                "ambig_ct": d.multi_contexts.sum(),
            }
        ),
        include_groups=False,
    )
    .reset_index()
)
print(z.query("h==0.8 or h==0.95").to_string(index=False))
save(z, "genetic_counts")
print(l.query("lead=='chr5:132397705:G:C' and h==.8"))
