from pathlib import Path
import numpy as np, pandas as pd, sys
from scipy import stats as st

D = Path(__file__).resolve().parent
W = D.parent
R = W.parent
V = R / "regional_validation"
Q = D / "private"
O = D / "public"
cat = pd.read_table(V / "landscape/catalog.tsv").set_index("short")
exclude = "CXCL8 S100A12 CXCL9 CXCL10".split()
pan = {k: [g for g in v.split("|") if g not in exclude] for k, v in cat.genes.items()}
blocks = {
    "M": "TYROBP FCER1G CSF1R AIF1 LST1",
    "T": "TRAC CD3D CD3E CD2",
    "F": "DCN LUM COL1A1 COL3A1",
    "E": "KRT8 KRT18 KRT19 EPCAM",
}
wanted = sorted(set(sum(pan.values(), []) + exclude + " ".join(blocks.values()).split()))


def z(a):
    return (a - a.mean()) / a.std(ddof=0)


def out(d, key):
    if not isinstance(d, pd.DataFrame):
        d = pd.DataFrame(d)
    d.to_csv(O / (key + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return d


def score(y, idx=None):
    a = y.loc[idx] if idx is not None else y
    x = ((y - a.mean()) / a.std(ddof=0)).replace([np.inf, -np.inf], np.nan).dropna(axis=1)
    assert len(set(exclude) & set(x)) == 4
    vals = {
        "Intensity": x[exclude].mean(1),
        "Balance": x[exclude[:2]].mean(1) - x[exclude[2:]].mean(1),
    }
    for k, b in blocks.items():
        vals[k] = x[x.columns.intersection(b.split())].mean(1)
    for k, gl in pan.items():
        obs = x.columns.intersection(gl)
        vals[k] = x[obs].mean(1) if len(obs) >= max(4, 2 * len(gl) / 3) else np.nan
    v = pd.DataFrame(vals)
    u = v.loc[idx] if idx is not None else v
    return (v - u.mean()) / u.std(ddof=0)


def gut():
    sys.path.insert(0, str(V / "patients"))
    import query as iq

    s = iq.samples.query('kind=="RNA-seq"')
    ky = ["pid", "visit", "tissue", "proc"]
    m = s[~s.duplicated(ky[:-1], False)].merge(
        iq.hist[ky + ["h", "injury", "maximum"]], on=ky, validate="1:1"
    )
    m = m.merge(iq.participants[["pid", "dataset"]], on="pid", validate="m:1")
    m["age"] = pd.to_datetime(m.visit).dt.year - m.birth_year
    m["female"] = m.sex.str.lower().str.startswith("f").astype(int)
    m["ileal"] = m.tissue.str.startswith("ileum").astype(int)
    m["uc"] = (m.dx == "UC").astype(int)
    m["resected"] = (m.proc == "resection").astype(int)
    m["Berlin"] = m.dataset.str.contains("berlin").astype(int)
    m["visit_key"] = m.groupby(["pid", "visit"]).ngroup()
    assert m.injury.between(0, 1).all() and m.sample_id.is_unique
    print(m.shape, m.pid.nunique(), m.age.isna().sum(), m.groupby("dx").pid.nunique(), flush=True)
    en = (
        pd.read_table(R / "reference_atlas/core/ensembl.tsv")
        .drop_duplicates("gene", keep=False)
        .set_index("gene")
        .id
    )
    gg = dict(iq.db.execute("select ensg,hgnc_symbol from genes"))
    keep = {en[k]: k for k in wanted if k in en and gg.get(en[k]) == k}
    sql = "select gene_id,tpm from data_rnaseq where sample_id=?"
    y = pd.DataFrame(
        [
            {keep[k]: np.log2(1 + v) for k, v in iq.db.execute(sql, [i]) if k in keep}
            for i in m.sample_id
        ]
    )
    print(y.shape, y.isna().sum().sum(), flush=True)
    assert y.shape[1] > 900
    sr = iq.blood.copy()
    check = m.merge(iq.a[["sample_id", "l"]], on="sample_id", how="inner")
    assert len(check) == 186
    e = y.loc[m.sample_id.isin(check.sample_id), exclude].copy()
    e["dx"] = m.dx
    s = e.groupby("dx")[exclude].transform(z).mean(1).groupby(e.dx).transform(z)
    assert np.allclose(s, check.l)
    m = m.merge(sr, on=ky[:2], how="left", validate="m:1")
    pd.to_pickle((m, y), Q / "IBD.pkl")
    print("Verified scoring against previous index biopsies", len(s))


if __name__ == "__main__":
    gut()
