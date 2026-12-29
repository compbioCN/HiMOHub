from pathlib import Path
import sys, sqlite3, numpy as np, pandas as pd, json
from contextlib import closing

W = Path(__file__).resolve().parents[1]
R = W.parent
C = W / "clinical"
sys.path.insert(0, str(R / "program_families/clinical"))
import pf030 as pf

L = pd.read_table(R / "regulatory_evidence/regulatory/strict_replication.tsv")
panels = (
    pd.read_table(R / "paired_tissues/space/public/genes.tsv")
    .groupby("signal")
    .gene.apply(list)
    .to_dict()
)
panels.update(
    Local=["CXCL9", "CXCL10", "S100A12", "CXCL8"],
    Tcell=["GZMA", "GZMB", "GZMH", "PRF1", "GNLY", "CCL5"],
    Phagocyte=["C1QA", "APOE", "TREM2", "LIPA", "APOC1", "FOLR2"],
)
V = R / "program_catalog/phenotype"
wanted = set(
    sum(panels.values(), [])
    + list(L.gene)
    + [
        "PTPRC",
        "CD68",
        "MZB1",
        "DUOX2",
        "RNASET2",
        "ITGAX",
        "CD3G",
        "LTB",
        "LYZ",
        "FCN1",
        "S100A8",
        "CD163",
        "IL1B",
        "CSF3R",
        "FCGR3B",
        "MPO",
        "CXCR2",
        "OSM",
        "S100A12",
        "IL1RN",
        "CXCL11",
        "IFNG",
        "TNF",
        "HLA-DRA",
    ]
)
with closing(sqlite3.connect(pf.source().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
    ids, u = pf.cohort(db)
    en = (
        pd.read_table(R / "reference_atlas/core/ensembl.tsv")
        .drop_duplicates("gene", keep=False)
        .set_index("gene")
        .id
    )
    gg = dict(db.execute("select ensg,hgnc_symbol from genes"))
    keep = {en[k]: k for k in sorted(wanted) if k in en and gg.get(en[k]) == k}
    sql = (
        "select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ("
        + ",".join("?" * len(keep))
        + ")"
    )
    Y = pd.DataFrame(
        [{keep[k]: np.log2(1 + v) for k, v in db.execute(sql, [i, *keep])} for i in ids]
    )
m = pd.read_table(V / "mucosa_meta.tsv")
x = pd.read_table(V / "mucosa_expression.tsv")
print("unique genes", len(keep), Y.shape, "missing", wanted - set(Y.columns))
print("NA", Y.isna().sum().sum())
k = Y.columns.intersection(x.columns)
assert np.allclose(Y.iloc[m.site_idx][k], x[k], atol=1e-6)
print("verified", len(k), "genes")
print(u.columns[:19])
pd.to_pickle((u, Y, m, panels), C / "input.pkl")
