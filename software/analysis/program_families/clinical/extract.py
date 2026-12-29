from common import *
from openpyxl import load_workbook

w = load_workbook(base / "refs/supp2.xlsx", read_only=True, data_only=True)


def tbl(name):
    z = w[name].values
    cols = next(z)
    return pd.DataFrame(z, columns=cols)


ip = (
    tbl("SuppTable8_IPSS_scores")
    .dropna(axis=1, how="all")
    .rename(
        columns={
            "sample_id": "serum_id",
            "IBD.IPSS": "IBD_IPSS",
            "CD.IPSS": "CD_IPSS",
            "UC.IPSS": "UC_IPSS",
        }
    )
)
print(ip.shape, ip.columns)
ip = ip.dropna(how="all").drop_duplicates()
print(ip.shape, ip.serum_id.duplicated().sum(), ip.isna().sum())
print(ip.date.dtype)
assert not ip.serum_id.duplicated().any()
ip.date = pd.to_datetime(ip.date).dt.strftime("%Y-%m-%d")
q = tbl("SuppTable7_IPSS").dropna(axis=1, how="all")
print(q.head())
save(q, "ipss_list")
bm = tbl("SuppTable9_bMIS_scores").dropna(how="all").drop_duplicates()
bm.date = pd.to_datetime(bm.date).dt.strftime("%Y-%m-%d")
print("bMIS", bm.shape, bm.sample_id.duplicated().sum(), bm.isna().sum())
# Build all tissue-level sets by reusing the frozen matching rule before taking one site per person.
scr = (old / "ibdome.py").read_text().split("with closing(sqlite3")[0]
scr = (
    scr.replace("r=r.drop_duplicates('subject_id').copy()", "r=r.copy()")
    .replace("r.shape[0]==186 and ", "")
    .replace("save(ids", "save(ids")
)
scr = scr.replace("ids.to_csv(out/'ibdome_panel.tsv',sep='\\t',index=False)", "pass")
scr = scr.replace("from base import *", "from base import pilot")
exec(scr)
with closing(sqlite3.connect(source().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
    r = paired(db).reset_index(drop=True)
    print(r.date.iloc[0], ip.date.iloc[0])
    en = pd.read_sql_query(
        "select subject_id,date,SES_CD,UCEIS from samples join data_endoscopy using(sample_id)", db
    )
    print(len(en), en.groupby(["subject_id", "date"]).size().value_counts())
    en = en.drop_duplicates()
    print(
        "duplicate records after collapsing",
        en.groupby(["subject_id", "date"]).size().value_counts(),
    )
    er = (
        en.groupby(["subject_id", "date"])
        .agg(lower=("SES_CD", "min"), upper=("SES_CD", "max"))
        .reset_index()
    )
    en = en[~en.duplicated(["subject_id", "date"], keep=False)]
    r = r.merge(er, on=["subject_id", "date"], how="left", validate="m:1")
    r = r.merge(
        bm,
        on=["sample_id", "date", "sampling_procedure", "tissue"],
        how="left",
        validate="1:1",
        sort=False,
    )
    r["bMIS"] = np.where(r.dx == "CD", r.bMIS_CD, r.bMIS_UC)
    print("bMIS matched", r.bMIS.notna().sum(), len(r))
    r = r.merge(en, on=["subject_id", "date"], how="left", validate="m:1")
    r["endoscopy"] = np.where(r.dx == "CD", r.SES_CD, r.UCEIS)
    print(
        "all",
        r.dropna(subset="endoscopy").subject_id.nunique(),
        r.groupby("dx").subject_id.nunique(),
    )
    r = r.merge(ip, on=["serum_id", "date"], how="left", validate="m:1")
    r["IPSS"] = np.where(r.dx == "CD", r.CD_IPSS, r.UC_IPSS)
    print("IPSS coverage", r.IPSS.notna().sum(), len(r))
    r["person"] = r.groupby("subject_id").ngroup()
    r["day"] = r.groupby(["subject_id", "date"]).ngroup()
    r["site_idx"] = np.arange(len(r))
    r["center"] = r.dataset.str.replace("ibdome_", "").str.title()
    r["female"] = r.sex.eq("female").astype(int)
    r["ileal"] = r.region.eq("ileum").astype(int)
    r["resected"] = r.sampling_procedure.eq("resection").astype(int)
    sets0 = pd.read_csv(root / "program_discovery/discovery/sets.tsv", sep="\t").iloc[:7]
    genes = sorted(set("|".join(sets0.genes).split("|")))
    lookup = ids = pd.read_csv(root / "reference_atlas/core/ensembl.tsv", sep="\t")
    g = dict(db.execute("select ensg,hgnc_symbol from genes"))
    ids = lookup[lookup.gene.isin(genes)].drop_duplicates("gene", keep=False)
    ids = ids[ids.apply(lambda x: g.get(x.id) == x.gene, axis=1)]
    print("matched", len(ids), len(genes))
    z = (
        "select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ("
        + ",".join(["?"] * len(ids))
        + ")"
    )
    C = []
    for s in r.sample_id:
        C.append({g[k]: np.log2(1 + v) for k, v in db.execute(z, [s, *ids.id])})
    C = pd.DataFrame(C).sort_index(axis=1)
    print(C.shape)
    for key, lst in zip(sets0.key, sets0.genes):
        u = C.columns.intersection(lst.split("|"))
        print(key, len(u), C[u].isna().sum().sum())
        if len(u) >= 24:
            r[key] = C[u].mean(1)
    save(C.assign(site_idx=np.arange(len(C))), "ileal_transcripts")
    x = r.drop_duplicates("subject_id").copy()
    d = get("ibdome")
    assert np.allclose(x.pathology, d.pathology) and np.allclose(x.tissue_score, d.tissue_score)
    print(
        "correlation",
        x.groupby("dx").apply(
            lambda a: a[["IPSS", "endoscopy", "tissue_score", "pathology"]].corr()
        ),
    )
    columns = [
        "lower",
        "upper",
        "bMIS",
        "IPSS",
        "IBD_IPSS",
        "CD_IPSS",
        "UC_IPSS",
        "person",
        "day",
        "site_idx",
    ] + [k for k in sets0.key if k in x]
    save(
        d.merge(x[columns].reset_index(drop=True), left_index=True, right_index=True), "index_site"
    )
    save(
        r[
            [
                "dx",
                "CXCL9",
                "pathology",
                "tissue_score",
                "serum_score",
                "matched_RNA",
                "endoscopy",
                "tissue",
                "region",
                "sampling_procedure",
                "female",
                "ileal",
                "resected",
                "center",
                "age",
            ]
            + columns
        ],
        "all_sites",
    )
