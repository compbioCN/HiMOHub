import pandas as pd, numpy as np, sys, sqlite3
from pathlib import Path

D = Path(__file__).resolve().parent
O = D / "public"
W = D.parent
R = W.parent
C = R / "program_families/clinical"
sys.path.insert(0, str(C))
import pf030 as pf

db = sqlite3.connect(pf.source().as_uri() + "?mode=ro&immutable=1", uri=True)
rd = lambda q: pd.read_sql_query(q, db)
u, Y, m, pan = pd.read_pickle(R / "clinical_validation/clinical/input.pkl")
q = pd.read_pickle(R / "paired_tissues/paired/local/scores.pkl")[0]
ids, u0 = pf.cohort(db)
index = u.loc[m.site_idx].copy()
samples = rd(
    """select sample_id,subject_id as pid,date as visit,tissue,sampling_procedure as proc,sample_type as kind,disease,sex,birth_year from samples join subjects using(subject_id) where disease in ('Crohn''s disease','Ulcerative colitis')"""
)
samples["dx"] = np.where(samples.disease.str.startswith("Crohn"), "CD", "UC")
keys = ["pid", "visit"]
k = samples.set_index("sample_id").loc[ids].reset_index()
assert (k.tissue == u.tissue).all()
index = k.loc[m.site_idx].copy()
index.index = m.index
assert index.pid.is_unique
samp = samples[samples.kind == "Olink"]
samp = samp[~samp.duplicated(keys, keep=False)]
assays = rd("select sample_id,Assay,NPX from data_olink").pivot(
    index="sample_id", columns="Assay", values="NPX"
)
four = ["CXCL9", "CXCL10", "EN-RAGE", "IL8"]
blood = (
    samp[keys + ["sample_id"]]
    .merge(assays.dropna(subset=four), on="sample_id")
    .drop(columns="sample_id")
)
hist = samples[samples.kind == "histopathology"].merge(
    rd("select * from data_histopathology"), on="sample_id"
)
hist["h"] = np.where(hist.dx == "CD", hist.modified_naini_cortina_score, hist.modified_riley_score)
hist = hist.dropna(subset=["h", "tissue"])
hist["index_pid"] = hist.pid.isin(index.pid)


def z(x):
    return (x - x.mean()) / x.std(ddof=0)


if __name__ == "__main__":
    print(hist.groupby("tissue").h.agg(["size", "min", "max"]))
    print(rd("select * from max_histopathology_scores"))
    print(hist.groupby(keys + ["proc"]).size().value_counts())
    print(
        hist.merge(blood, on=keys)
        .groupby(["dx", "index_pid", "proc", *keys])
        .size()
        .unstack(["dx", "index_pid", "proc"])
        .apply(pd.Series.value_counts)
        .fillna(0)
        .astype(int)
        .to_string()
    )
    print(samples.visit.dtype)
    print(hist.pid.nunique(), len(index), hist.duplicated(keys + ["tissue", "proc"]).sum())
mx = rd(
    "select tissue,sampling_procedure as proc,max_modified_naini_cortina_score as CD,max_modified_riley_score as UC from tissues join max_histopathology_scores using(tissue_coarse)"
)
hist = hist.merge(mx, on=["proc", "tissue"], how="left", validate="m:1")
hist["maximum"] = np.where(hist.dx == "CD", hist.CD, hist.UC)
hist["injury"] = hist.h / hist.maximum
participants = rd(
    "select subject_id as pid,riskfactor_nicotine,first_diagnosis,localization_cd,localization_uc,disease_course,dataset from subjects"
)
hist = hist[~hist.duplicated(keys + ["tissue"], keep=False)].copy()
a = index.merge(participants, on="pid").merge(
    hist[["pid", "visit", "proc", "tissue", "h", "maximum", "injury"]],
    on=["pid", "visit", "proc", "tissue"],
    validate="1:1",
)
a = a.merge(blood, on=keys, validate="1:1")
assert np.array_equal(a.pid, index.pid)
assert np.array_equal(a.h, m.pathology)
a["duration"] = pd.to_datetime(a.visit).dt.year - pd.to_datetime(a.first_diagnosis).dt.year
a.loc[a.duration < 0, "duration"] = np.nan
a["extent"] = np.where(
    a.dx.eq("CD"), a.localization_cd.str.startswith("L3"), a.localization_uc.str.startswith("E3")
).astype(float)
a["complicated"] = a.disease_course.str.startswith(("B2", "B3")).astype(float)
a = a.join(pd.concat([q["IBDome CD"], q["IBDome UC"]]).drop(columns=["dx", "center", "site_idx"]))
assert a.injury.between(0, 1).all() and np.array_equal(a.h, a.pathology)
a["class"] = np.select(
    [a.high & a.low, a.high, ~a.low], ["Local", "Dual", "Circulating"], default="Lower"
)
a["gap"] = a.groupby("dx").l.rank(pct=True) - a.groupby("dx").b.rank(pct=True)
for dx, t in a.groupby("dx"):
    assert np.allclose(z(z(t[four]).mean(1)), t.b)
prots = [v for v in assays if v not in four]
h = hist[~hist.index_pid].merge(blood, on=keys).merge(participants[["pid", "dataset"]], on="pid")
h = h[h.injury.between(0, 1)].copy()
h["ileal"] = h.tissue.str.startswith("ileum").astype(int)
h["resected"] = h.proc.eq("resection").astype(int)
h["age"] = pd.to_datetime(h.visit).dt.year - h.birth_year
h["Berlin"] = h.dataset.str.contains("berlin").astype(int)
h["female"] = h.sex.str.lower().str.startswith("f").astype(int)
h["nonpref"] = np.where(h.dx == "CD", 1 - h.ileal, h.ileal)
v = (
    h.sort_values(["pid", "visit", "nonpref", "proc", "tissue"])
    .drop_duplicates("pid")
    .reset_index(drop=True)
)
assert not set(v.pid) & set(a.pid)
v["b"] = v.groupby("dx").CXCL9.transform(z)
for dx, t in v.groupby("dx"):
    c = a[a.dx == dx]
    e = z(c[four]).mean(1).std(ddof=0)
    v.loc[t.index, "b"] = ((t[four] - c[four].mean()) / c[four].std(ddof=0)).mean(1) / e
