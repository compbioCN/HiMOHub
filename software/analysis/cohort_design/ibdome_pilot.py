"""Exploratory within-person associations in IBDome. No participant exports."""

from contextlib import closing
from pathlib import Path
import sqlite3
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from ibdome_pairs import source

here = Path(__file__).resolve().parent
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
    ids.to_csv(here / "ibdome_panel.tsv", sep="\t", index=False)
    return r


def estimates(A, C):
    ranks = rankdata(A, axis=0)
    X = np.column_stack([C, ranks[:, 4]])
    residual = ranks[:, :4] - X @ np.linalg.lstsq(X, ranks[:, :4], rcond=None)[0]
    cor = np.corrcoef(residual.T)
    ts, tp, sp = cor[0, 1], cor[0, 2], cor[1, 2]
    return np.array([tp, sp, ts, tp - sp, cor[3, 2], cor[3, 1], cor[3, 2] - sp])


def fit(d, dx, label, rng, boot):
    A = d[["tissue_score", "serum_score", "pathology", "matched_RNA", "age"]].to_numpy(float)
    z = pd.get_dummies(
        d[["region", "sampling_procedure", "batch", "dataset", "sex"]], drop_first=True, dtype=float
    )
    C = np.column_stack([np.ones(len(d)), z.to_numpy()])
    p = estimates(A, C)
    stat = [
        "tissue_vs_pathology",
        "serum_vs_pathology",
        "tissue_vs_serum",
        "difference_tissue_minus_serum_vs_pathology",
    ]
    stat += [
        "matched_RNA_vs_pathology",
        "matched_RNA_vs_serum",
        "difference_matched_RNA_minus_serum_vs_pathology",
    ]
    a = np.empty((boot, len(stat)))
    for i, index in enumerate(rng.integers(0, len(d), (boot, len(d)))):
        a[i] = estimates(A[index], C[index])
    assert np.isfinite(a).all()
    ci = np.percentile(a, [2.5, 97.5], axis=0)
    rows = []
    for i, k in enumerate(stat):
        rows.append(
            dict(
                dx=dx,
                selection=label,
                people=len(d),
                ileum=int((d.region == "ileum").sum()),
                biopsy=int((d.sampling_procedure == "biopsy").sum()),
                metric=k,
                estimate=p[i],
                lower95=ci[0, i],
                upper95=ci[1, i],
                bootstrap=boot,
            )
        )
    return rows


if __name__ == "__main__":
    with closing(sqlite3.connect(source().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        table = paired(db)
    rows = []
    rng = np.random.default_rng(789021)
    for dx, d in table.groupby("dx"):
        print(
            dx, d[["region", "sampling_procedure", "batch", "dataset"]].value_counts(), flush=True
        )
        rows += fit(d, dx, "one_per_person", rng, 4000)
        bio = d[d.sampling_procedure == "biopsy"]
        if len(bio) >= 30 and len(bio) < len(d):
            rows += fit(bio, dx, "biopsy_only", rng, 2000)
        local = d[d.region == ("ileum" if dx == "CD" else "colorectum")]
        if len(local) >= 30 and len(local) < len(d):
            rows += fit(local, dx, "CD_ileum_or_UC_colorectum", rng, 2000)
    t = pd.DataFrame(rows)
    t.to_csv(here / "ibdome_pilot.tsv", sep="\t", index=False, float_format="%.6g")
    print(t.round(3).to_string(index=False))
