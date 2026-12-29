from panels22 import *
import sys

sys.path.insert(0, str(V / "patients"))
import query as iq

d = iq.rd(
    """select sample_id,subject_id as pid, date as visit,tissue,sampling_procedure as proc, sample_type as kind, disease,sex,birth_year,dataset,batch from samples join subjects using(subject_id) where disease in ('Crohn''s disease','Ulcerative colitis','non-IBD') and sampling_procedure='biopsy' and sample_type in ('RNA-seq','histopathology')"""
)
ky = ["pid", "visit", "tissue", "proc"]
h = d[d.kind == "histopathology"].merge(iq.rd("select * from data_histopathology"), on="sample_id")
h = h[~h.duplicated(ky, keep=False)]
s = d[d.kind == "RNA-seq"]
s = s[~s.duplicated(ky, keep=False)]
t = s.merge(h[ky + ["modified_naini_cortina_score", "modified_riley_score"]], on=ky, validate="1:1")
t["dx"] = t.disease.str[:1].map({"C": "CD", "U": "UC", "n": "Ref"})
t["h"] = np.select(
    [t.dx == "CD", t.dx == "UC"],
    [t.modified_naini_cortina_score, t.modified_riley_score],
    default=t[["modified_naini_cortina_score", "modified_riley_score"]].max(1),
)
t = t[t.h.notna() & ((t.dx != "Ref") | (t.h == 0))].copy()
t["age"] = pd.to_datetime(t.visit).dt.year - t.birth_year
t["female"] = t.sex.eq("female").astype(int)
t["ileal"] = t.tissue.str.startswith("ileum").astype(int)
t["Berlin"] = t.dataset.str.contains("berlin").astype(int)
r = iq.rd(
    """select sample_id,subject_id as pid,date as visit from samples join subjects using(subject_id) where disease in ('Crohn''s disease','Ulcerative colitis','non-IBD') and sample_type='Olink'"""
)
r = r[~r.duplicated(ky[:2], keep=False)].merge(iq.assays, on="sample_id")
t = t.merge(r.drop(columns="sample_id"), on=ky[:2], how="left", validate="m:1")
t["zero"] = t.h.eq(0)
t["blood"] = t[iq.four].notna().all(1)
t["arm"] = np.where(t.dx == "Ref", "Reference", np.where(t.zero, "Zero", "Positive"))
print(
    t.groupby(["arm", "dx", "blood"]).pid.agg(["size", "nunique"]),
    pd.crosstab(t.arm, t.tissue),
    pd.crosstab(t.arm, t.batch),
    flush=True,
)
print(t.groupby(["dx", "arm"]).agg(dict(Berlin="mean", ileal="mean", age="mean")), flush=True)
en = (
    pd.read_table(R / "reference_atlas/core/ensembl.tsv")
    .drop_duplicates("gene", keep=False)
    .set_index("gene")
    .id
)
gg = dict(iq.db.execute("select ensg,hgnc_symbol from genes"))
wanted = set(sum(panels.values(), [])) | set(["PTPRC", "CXCL9", "CXCL10", "S100A12", "CXCL8"])
keep = {en[k]: k for k in wanted if k in en and gg.get(en[k]) == k}
sql = "select gene_id,tpm from data_rnaseq where sample_id=?"
x = pd.DataFrame(
    [
        {keep[k]: np.log2(1 + v) for k, v in iq.db.execute(sql, [i]) if k in keep}
        for i in t.sample_id
    ]
)
print(x.shape, "missing", wanted - set(x))
print(t.groupby("pid").size().value_counts())
print(pd.crosstab(t.groupby("pid").zero.sum(), t.groupby("pid").zero.count()))
pd.to_pickle([t, x, iq.assays.columns.tolist()], Q / "gut.pkl")
