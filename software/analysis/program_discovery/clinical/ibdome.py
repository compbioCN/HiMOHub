from base import *
from contextlib import closing
from pathlib import Path
import sqlite3
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from ibdome_pairs import source

here = pilot
chem = ["CXCL9", "CXCL10", "CXCL11"]
genes = (
    pd.read_csv(here.parent / "cohort_inventory/atlas/programs.tsv", sep="\t")
    .set_index("program")
    .at["MP_Epithelial_01", "top30"]
    .split("|")
)
genes = [k for k in genes if k not in chem]
ids = pd.read_csv(here.parent / "reference_atlas/core/ensembl.tsv", sep="\t")
matched_ids = ids[ids.gene.isin(chem)]
assert len(matched_ids) == matched_ids.gene.nunique() == 3
ids = ids[ids.gene.isin(genes)]
assert len(genes) == len(ids) == ids.gene.nunique() == ids.id.nunique() == 29


def paired(db):
    meta = pd.read_sql_query(
        """select s.sample_id, s.subject_id, s.date, s.sample_type, s.sampling_procedure, s.tissue,
          s.batch, u.disease, u.sex,u.dataset, cast(substr(s.date,1,4) as integer)-u.birth_year as age
          from samples s join subjects u using(subject_id)
          where sample_type in ('RNA-seq','histopathology','Olink')
            and u.disease in ('Crohn''s disease','Ulcerative colitis')""",
        db,
    )
    assert meta.date.notna().all()
    day = ["subject_id", "date"]
    loc = day + ["tissue"]

    def unique(d, keys):
        return d[~d.duplicated(keys, keep=False)].copy()

    r = unique(meta[meta.sample_type == "RNA-seq"], loc)
    r = r[r.sampling_procedure.isin(["biopsy", "resection"]) & r.tissue.notna()].copy()
    y = unique(meta[meta.sample_type == "histopathology"], loc)
    y = y.merge(
        pd.read_sql_query("select * from data_histopathology", db), on="sample_id", validate="1:1"
    )
    y["pathology"] = np.where(
        y.disease == "Ulcerative colitis", y.modified_riley_score, y.modified_naini_cortina_score
    )
    keys = loc + ["sampling_procedure"]
    r = r.merge(y[keys + ["pathology"]].dropna(), on=keys, validate="1:1")
    p = unique(meta[meta.sample_type == "Olink"], day)
    proteins = pd.read_sql_query(
        "select sample_id,assay as protein,NPX from data_olink where assay in ('CXCL9','CXCL10','CXCL11')",
        db,
    )
    p = p[p.sampling_procedure == "serum"].merge(
        proteins.pivot(index="sample_id", columns="protein", values="NPX"),
        on="sample_id",
        validate="1:1",
    )
    p = p.rename(columns={"sample_id": "serum_id"})
    r = r.merge(p[day + chem + ["serum_id"]].dropna(), on=day, validate="m:1")
    assert r.subject_id.nunique() == 186
    r["dx"] = np.where(r.disease == "Ulcerative colitis", "UC", "CD")
    r["region"] = np.where(
        r.tissue.str.startswith("ileum"),
        "ileum",
        np.where(r.tissue == "anastomosis", "anastomosis", "colorectum"),
    )
    # One sample per person. Selection uses date, anatomy and procedure only.
    r["nonpreferred"] = np.where(r.dx == "CD", r.region != "ileum", r.region != "colorectum")
    r = r.sort_values(day + ["nonpreferred", "sampling_procedure", "tissue"])
    print(
        r.groupby("dx").agg(
            eligible_sites=("subject_id", "size"), people=("subject_id", "nunique")
        ),
        flush=True,
    )
    r = r.drop_duplicates("subject_id").copy()
    assert r.shape[0] == 186 and r[["age", "sex", "batch", "dataset"] + chem].notna().all().all()
    g = dict(db.execute("select ensg,hgnc_symbol from genes"))
    both = pd.concat([ids, matched_ids])
    assert all(g[k] == v for k, v in zip(both.id, both.gene))
    q = (
        "select gene_id,tpm,raw_counts from data_rnaseq where sample_id=? and gene_id in ("
        + ",".join(["?"] * len(both))
        + ")"
    )
    t = []
    for s in r.sample_id:
        rows = list(db.execute(q, [s, *both.id]))
        assert len(rows) == 32 and sum(z[2] for z in rows) > 0
        tpm = {g[k]: np.log2(1 + v) for k, v, _ in rows}
        t.append([np.mean([tpm[k] for k in panel]) for panel in (genes, chem)])
    r[["tissue_score", "matched_RNA"]] = np.array(t)
    r["serum_score"] = r[chem].mean(axis=1)
    assert np.isfinite(r[["tissue_score", "matched_RNA", "serum_score", "pathology"]]).all().all()
    ids.to_csv(out / "ibdome_panel.tsv", sep="\t", index=False)
    return r


with closing(sqlite3.connect(source().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
    r = paired(db).reset_index(drop=True)
    ser = pd.read_sql_query(
        "select sample_id as serum_id,Assay as assay,UniProt as accession, OlinkID as oid,NPX from data_olink",
        db,
    )
    endo = pd.read_sql_query(
        "select subject_id,date,SES_CD,UCEIS from samples join data_endoscopy using(sample_id)", db
    )
    endo = endo[~endo.duplicated(["subject_id", "date"], keep=False)]
    r = r.merge(endo, on=["subject_id", "date"], how="left", validate="1:1")
    r["endoscopy"] = np.where(r.dx == "CD", r.SES_CD, r.UCEIS)
    r["center"] = r.dataset.str.replace("ibdome_", "").str.title()
    r["row"] = np.arange(len(r))
    r["female"] = (r.sex == "female").astype(int)
    r["ileal"] = r.region.eq("ileum").astype(int)
    r["resected"] = r.sampling_procedure.eq("resection").astype(int)
    print(r.groupby(["dx", "center", "region", "sampling_procedure"]).size())
    spec = ser[["assay", "oid", "accession"]].drop_duplicates()
    assert len(spec) == 92
    save(spec, "olink")
    r = r.merge(
        ser.pivot(index="serum_id", columns="oid", values="NPX"),
        on="serum_id",
        how="left",
        validate="1:1",
    )
    print(r.groupby(["dx", "center"])["endoscopy"].count())
    print(r.groupby("dx").pathology.describe())
    stool = pd.read_sql_query(
        """select subject_id,date,raw_counts,asv_id from data_16s join samples using(sample_id) where raw_counts>0 and sampling_procedure='stool' """,
        db,
    )
    assert not stool.duplicated(["subject_id", "date", "asv_id"]).any()
    st = (
        stool.groupby(["subject_id", "date"])
        .raw_counts.agg(reads="sum", richness="size", shannon=ss.entropy)
        .reset_index()
    )
    r = r.merge(st, on=["subject_id", "date"], how="left", validate="1:1")
    print("stool", r.groupby("dx").shannon.agg(["count", "min", "max"]))
    print(
        r.dropna(subset=["shannon"])[
            ["pathology", "tissue_score", "serum_score", "shannon", "richness", "reads"]
        ].corr("spearman")
    )
    # Subjects can have no linked treatment entry even if medication was taken.
    meds = pd.read_sql_query(
        """select t.subject_id,u.timepoint as date,count(distinct t.treatment) as recorded_meds from subject_treatments t join subject_timepoints u using(subject_id,timepoint_id) group by t.subject_id,u.timepoint""",
        db,
    )
    r = r.merge(meds, on=["subject_id", "date"], how="left", validate="1:1")
    print("recorded", r.groupby("dx").recorded_meds.count())
    r = r.drop(
        columns=[
            "subject_id",
            "date",
            "sample_id",
            "serum_id",
            "sex",
            "batch",
            "dataset",
            "SES_CD",
            "UCEIS",
        ]
    )
    save(r, "ibdome")
