from base import *

d = pd.read_pickle(C / "extended.pkl")
m, x = d["Kidney"]
g = m[~m.who.isin(["35", "38"])]
d["Kidney"] = (g, x.loc[g.index])
for n in [121212, 157194]:
    m = meta(n)
    X = rd(files(n).path.iloc[-1], index_col=0)
    assert set(m.title) == set(X.columns)
    assert (X >= 0).all().all()
    X = np.log2(1 + X * (1e6 / X.sum()))
    if n == 157194:
        ens = (
            rd(R / "reference_atlas/core/ensembl.tsv")
            .drop_duplicates("gene", keep=False)
            .drop_duplicates("id", keep=False)
            .set_index("id")
            .gene
        )
        X.index = X.index.map(ens)
    X = X.groupby(X.index).mean().T.loc[m.title].set_axis(m.index)
    if n == 121212:
        m["site"] = m["m_skin type"].map(
            {"non-lesional": "Other", "lesional": "Lesion", "chronic_lesion": "Lesion"}
        )
        m["who"] = m.title.str.extract("(^[A-Z]+_[0-9]+)")[0]
        gs = [
            ("PsO", m[m["m_patient's condition"] == "PSO"]),
            ("AD", m[m["m_patient's condition"] == "AD"]),
        ]
    else:
        m["site"] = m.source_name.map({"m0_AL": "Lesion", "m0_AN": "Other"})
        m["who"] = m["m_patient id"]
        gs = [("AD2", m[m.site.notna()])]
    for key, t in gs:
        g = t[t.groupby("who").site.transform("nunique") == 2]
        assert not g.duplicated(["who", "site"]).any()
        d[key] = (g, X.loc[g.index])
        print(key, len(g), set(["CXCL8", "CXCL9", "CXCL10", "S100A12"]) - set(X))
m = meta(64913)
g = m[m.m_diagnosis == "Severe Asthmatic"].copy()
g["site"] = g["m_cell type"].str.split().str[0]
g["who"] = g["m_patient id"]
g = g[g.groupby("who").site.transform("nunique") == 2]
assert (
    not g.duplicated(["who", "site"]).any()
    and (g.groupby("who")[["m_Sex", "m_age"]].nunique() == 1).all().all()
)
am = rd(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
mp = am[am.platform.eq("GPL570")].set_index("feature").symbol
with gzip.open(file(64913), "rb") as fh:
    for l in fh:
        if l.startswith(b"!series_matrix_table_begin"):
            break
    E = rd(fh, comment="!", index_col=0)
x = E.groupby(mp).median().T.loc[g.index]
d["Airway"] = (g, x)
for n, (m, x) in d.items():
    print(n, x.shape, m.site.value_counts().to_dict())
    assert x.index.equals(m.index)
pd.to_pickle(d, C / "all.pkl")
