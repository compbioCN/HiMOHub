"""Map frozen program genes to IBDome mucosal RNA and serum proteins on each person's index visit."""

from pathlib import Path
import pandas as pd, numpy as np, sys

home = Path(__file__).resolve().parent
root = home.parents[1]
sys.path.insert(0, str(root / "program_families/clinical"))
import pf030 as pf

fam = pd.read_table(home.parent / "atlas13/names.tsv")
gene_sets = {
    r.signature: r.genes.split("|")
    for r in fam.itertuples()
    if r.signature in ["PF001", "PF004", "PF006", "PF009", "PF011", "PF016"]
}
with pf.closing(pf.sqlite3.connect(pf.source().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
    ids, u = pf.cohort(db)
    mp = (
        pd.read_table(root / "reference_atlas/core/ensembl.tsv")
        .drop_duplicates("gene", keep=False)
        .set_index("gene")
        .id
    )
    source_map = dict(db.execute("select ensg,hgnc_symbol from genes"))
    keep = {
        mp[g]: g
        for g in sorted(set(sum(gene_sets.values(), [])))
        if g in mp.index and source_map.get(mp[g]) == g
    }
    sql = (
        "select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ("
        + ",".join("?" * len(keep))
        + ")"
    )
    Y = pd.DataFrame(
        [{keep[k]: np.log2(1 + v) for k, v in db.execute(sql, [i, *keep])} for i in ids]
    )
    sql = """select assay,NPX from samples a join samples b on b.subject_id=a.subject_id and b.date=a.date join data_olink o on o.sample_id=b.sample_id where a.sample_id=? and b.sample_type='Olink' and b.sampling_procedure='serum'"""
    serum = pd.DataFrame([dict(db.execute(sql, [i])) for i in ids])
    assert np.allclose(serum.CXCL9, u.CXCL9)
ix = pd.read_table(home.parent / "clinical/data/conditional_input.tsv")
ix = ix[
    [
        "site_idx",
        "dx",
        "center",
        "pathology",
        "age",
        "female",
        "ileal",
        "resected",
        "Berlin",
        "IPSS",
        "PTPRC",
        "EPCAM",
        "CD68",
    ]
].copy()
assert ix.site_idx.nunique() == 186 and u.iloc[ix.site_idx].person.nunique() == 186
assert np.allclose(ix.pathology, u.iloc[ix.site_idx].pathology)
ix.to_csv("mucosa_meta.tsv", sep="\t", index=False)
Y.iloc[ix.site_idx].to_csv("mucosa_expression.tsv", sep="\t", index=False)
serum.iloc[ix.site_idx].to_csv("mucosa_serum.tsv", sep="\t", index=False)
print("Matrix shapes", ix.shape, Y.shape, serum.shape)
