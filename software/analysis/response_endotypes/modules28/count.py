import pandas as p

r = p.read_table("../program_families/atlas/foundation/all_rows_lineage.tsv.gz")
s = p.read_table(
    "../program_families/atlas/foundation/strata_clinical.tsv.gz",
    keep_default_na=False,
    dtype={"diagnosis_code": str},
)
m = p.read_table("../program_families/atlas/membership.tsv")
print(m.columns)
r = r[(r.n >= 20) & (r.mapped >= 10000)]
h = (
    s[s.uid.isin(r.uid)]
    .sort_values(["n", "uid"], ascending=[False, True])
    .drop_duplicates(["project", "tissue", "donor"])
)
h["train"] = h.block.isin(m.block)
x = h[["project", "tissue", "block", "diagnosis_code", "modality", "train", "uid"]].merge(
    r[["uid", "lineage"]]
)
c = (
    x.groupby(["project", "train", "tissue", "modality", "lineage"])
    .uid.nunique()
    .unstack(fill_value=0)
)
c = c[c.ge(10).sum(axis=1) >= 2]
c = c.loc[:, c.ge(10).sum(axis=0) >= 3]
c = c.reset_index()
c.project = c.project.str.replace("CELLxGENE/", "").str[:12]
print(c.to_string(index=False))
