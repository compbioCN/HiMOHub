from base import *

m = meta(32591)
ref = (
    rd(R / "discovery_cohort/design/gene_reference.tsv", dtype=str)
    .drop_duplicates("GeneID", keep=False)
    .drop_duplicates("Symbol", keep=False)
    .set_index("GeneID")
    .Symbol
)
with gzip.open(file(32591), "rb") as stream:
    for line in stream:
        if line.startswith(b"!series_matrix_table_begin"):
            break
    E = rd(stream, index_col=0, comment="!")
E.index = E.index.astype(str)
assert E.index.is_unique and set(E) == set(m.index)
X = E.groupby(ref).median().T.reindex(m.index)
print(
    "Genes",
    X.shape,
    "nans",
    X.isna().sum().sum(),
    set(["CXCL8", "CXCL9", "CXCL10", "S100A12"]) - set(X),
)
t = m[m["m_disease status"] == "LN patient"].copy()
t["site"] = np.where(t.m_tissue.str.lower().str.startswith("glom"), "Glom", "TI")
t["who"] = t["m_patient number"]
assert t.who.nunique() == 32 and t.groupby("who").site.nunique().min() == 2
d = pd.read_pickle(C / "sites.pkl")
d["Renal"] = (t, X.loc[t.index].dropna(axis=1))
pd.to_pickle(d, C / "extended.pkl")
