"""Load GSE186582 from the public GEO series matrix."""

from pathlib import Path
import csv, gzip, re, hashlib
import numpy as np, pandas as pd

D = Path(__file__).resolve().parent
Q = D / "private"
O = D / "public"
R = D.parents[1]


def extract():
    f = Q / "GSE186582_series_matrix.txt.gz"
    print("matrix", hashlib.sha256(f.read_bytes()).hexdigest())
    labels = {}
    with gzip.open(f, "rt") as src:
        for l in src:
            v = next(csv.reader([l], delimiter="\t"))
            if not v:
                continue
            if v[0] == "!series_matrix_table_begin":
                break
            if v[0] == "!Sample_characteristics_ch1":
                k = v[1].split(": ")[0]
                assert all(x.startswith(k + ": ") for x in v[1:])
                labels[k] = [x[len(k) + 2 :] for x in v[1:]]
            if v[0] in ["!Sample_title", "!Sample_geo_accession", "!Sample_platform_id"]:
                labels[v[0].split("_", 1)[1]] = v[1:]
        m = pd.DataFrame(labels).set_index("geo_accession")
        assert m.platform_id.eq("GPL570").all()
        x = pd.read_table(src, comment="!", index_col=0)
    assert x.columns.equals(m.index)
    print(x.shape, x.min().min(), x.max().max(), x.isna().sum().sum(), m.nunique())
    a = pd.read_table(R / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
    mp = a[a.platform.eq("GPL570")].set_index("feature").symbol
    print("mapped", len(mp), x.index.isin(mp.index).sum())
    assert mp.index.is_unique
    y = x.groupby(mp).median().T
    print(y.shape)
    pd.to_pickle((m, y), Q / "data.pkl")
    return m, y


if __name__ == "__main__":
    m, y = extract()
    for c in [
        "location",
        "rutgeerts",
        "gender",
        "smoking",
        "rutgeertrec",
        "postoperative anti tnf treatment",
    ]:
        print(c, m[c].value_counts())
    print(pd.crosstab(m["rutgeerts"], m["rutgeertrec"]))
    print(
        pd.crosstab(m["location"], m.title.str.replace(r"[0-9]+", "N", regex=True)).T.to_string()[
            :1550
        ]
    )
