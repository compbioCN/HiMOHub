from base import *

am = rd(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
ref = (
    rd(R / "discovery_cohort/design/gene_reference.tsv", dtype=str)
    .drop_duplicates("GeneID", keep=False)
    .drop_duplicates("Symbol", keep=False)
)
lung = ref.set_index("GeneID").Symbol
lung.index = lung.index + "_at"


def array(n):
    m = meta(n)
    g = m.platform.unique().item()
    mp = lung if n == 151052 else am[am.platform.eq(g)].set_index("feature").symbol
    assert mp.index.is_unique
    with gzip.open(file(n), "rb") as stream:
        for line in stream:
            if line.startswith(b"!series_matrix_table_begin"):
                break
        E = rd(stream, index_col=0, comment="!", dtype=None)
    assert E.index.is_unique and set(E) == set(m.index)
    X = E.groupby(mp).median().T.reindex(m.index)
    print(
        n,
        X.shape,
        "nans",
        X.isna().sum().sum(),
        set(["CXCL8", "CXCL9", "CXCL10", "S100A12"]) - set(X),
    )
    return m, X.dropna(axis=1)


sites = {}


def record(k, m, x):
    assert m.index.is_unique
    assert m.groupby("who").size().min() >= 2
    print(k, len(m), m.who.nunique(), m.site.value_counts().to_dict(), x.shape, flush=True)
    sites[k] = (m, x.loc[m.index])


def kidney():
    m = meta(200306)
    t = m.title.str.extract(
        r"(?i)patient (\d+),\s*(\w+)\s*biopsy,\s*([\w ]+)\s*\[([^\]]+)"
    ).dropna()

    def parts(s):
        a = s.str.upper().str.extract(r"^(?:X|AVG_)(\d+)([AB])")
        return a[0].astype("Int64").astype(str) + a[1]

    m = m.loc[t.index].assign(
        who=t[0],
        site=t[2].str.strip().str.lower().map({"glomeruli": "Glom", "tubulointerstitium": "TI"}),
        time=t[1].str.lower().map({"first": "A", "second": "B"}),
        response=m["m_clinical response group"],
    )
    assert ((m.who + m.time) == parts(t[3])).all()
    assert not m.duplicated(["who", "time", "site"]).any()
    out = []
    for site, g in m.groupby("site"):
        path = files(200306).loc[lambda t: t.name.str.contains("_" + site + "_")].path.item()
        x = rd(path, index_col="Name").rename(index={"IL8": "CXCL8"})
        x = x[x["Code.Class"] == "Endogenous"]
        x = x.T.loc[lambda t: t.index.str.startswith(("X", "Avg_"))]
        ix = parts(x.index.to_series())
        x = x[ix.notna()].copy()
        x.index = ix.dropna()
        assert set(x.index) == set(g.who + g.time) and x.index.is_unique
        y = x.loc[g.who + g.time].astype(float).set_axis(g.index)
        print(site, y.shape, y.isna().sum().sum(), y.min().min(), y.max().max())
        out.append(y)
    X = pd.concat(out).loc[m.index].dropna(axis=1)
    assert X.columns.is_unique
    pd.to_pickle((m, X), C / "kidney.pkl")
    g = m[m.time == "A"]
    record("Kidney", g[g.groupby("who").site.transform("size") == 2], X)


def main():
    m, x = array(153015)
    m = m[m.title.str.startswith("RA")].copy()
    m["who"] = m.title.str.split("_").str[0]
    m["site"] = m["m_joint size"].map({"large joint": "Large", "small joint": "Small"})
    assert m.site.notna().all()
    assert (m.groupby("who")[["m_age", "m_gender"]].nunique() == 1).all().all()
    record("Synovium", m, x)
    m, x = array(151052)
    m["who"] = m.m_patient
    m["site"] = "Lung"
    b = m[m["m_disease state"] == "Control"]
    pd.to_pickle((b, x.loc[b.index]), C / "control.pkl")
    record("Lung", m[m["m_disease state"] == "COPD"], x)
    m, x = array(201827)
    m = m[m.m_timepoint == "BL"].copy()
    m["who"] = m.m_subject
    m["site"] = m.m_tissue.map({"LS": "Lesion", "NL": "Other"})
    assert not m.duplicated(["who", "site"]).any()
    record("Skin", m[m.groupby("who").site.transform("size") == 2], x)
    kidney()
    m, x = array(100833)
    mm = pd.read_pickle(R / "holdout_studies/holdout/data/cd.pkl")[-1]
    s = pd.read_pickle(R / "holdout_studies/holdout/data/score.pkl")["CD"]
    g = mm[(mm.week == 0) & mm.who.isin(s.index) & mm.active.notna()].copy()
    g = g[g.groupby("who").active.transform("nunique") == 2].copy()
    g["anatomy"] = g.site
    g["site"] = np.where(g.active == 1, "Inflamed", "Other")
    h = x.loc[g.index].groupby([g.who, g.anatomy, g.site]).mean().reset_index()
    record("Gut", h[["who", "anatomy", "site"]], h.drop(columns=["who", "anatomy", "site"]))
    pd.to_pickle(sites, C / "sites.pkl")


main()
