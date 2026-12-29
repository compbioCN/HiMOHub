"""Source-aligned airway epithelial microarrays."""

from pathlib import Path
import gzip, io, sys, re
import numpy as np, pandas as pd
from scipy import stats

D = Path(__file__).resolve().parent
W = D.parent
R = W.parent
Q = D / "private"
O = D / "public"
T = R / "source_registry/tables"
M = pd.read_table(T / "manifest.tsv", usecols=["name", "path"])
gpl = R / "discovery_cohort/annotation/sources/GPL570.annot.gz"


def source(k):
    path = M.loc[M.name.eq(k + "_series_matrix.txt.gz"), "path"].iat[0]
    return gzip.open(path, "rt", errors="replace")


def inspect(k):
    print(k)
    with source(k) as f:
        for line in f:
            key = line.split("\t")[0]
            if key in [
                "!Sample_title",
                "!Sample_platform_id",
                "!Sample_data_processing",
                "!Sample_characteristics_ch1",
            ]:
                x = line.strip().replace('"', "").split("\t")[1:]
                if len(set(x)) < 10:
                    print(pd.Series(x).value_counts().to_dict().__str__()[:230])
                elif key == "!Sample_title":
                    print("titles", x[:3], x[-3:])
            if "matrix_table_begin" in line:
                print(next(f).strip()[:42], next(f).strip()[:82])
                return


def array(k):
    with source(k) as f:
        for line in f:
            if "matrix_table_begin" in line:
                break
        x = pd.read_csv(f, sep="\t", index_col=0, comment="!", low_memory=False)
    return x


def transform(k):
    m = pd.read_table(
        T / "geo_samples.tsv.gz",
        usecols=["project", "sample_id", "title", "characteristics_json", "platform"],
    )
    m = m[m.project == "GEO/" + k].set_index("sample_id")
    assert m.platform.unique().tolist() == ["GPL570"]
    with gzip.open(gpl, "rt", errors="replace") as f:
        for line in f:
            if "platform_table_begin" in line:
                break
        annotation = pd.read_table(f, comment="!", usecols=["ID", "Gene symbol"]).dropna()
    ann = annotation[annotation["Gene symbol"].str.fullmatch(r"[A-Za-z][a-zA-Z0-9.-]+")].set_index(
        "ID"
    )["Gene symbol"]
    x = array(k)
    assert m.index.is_unique and set(x) == set(m.index)
    q0, q1 = np.nanpercentile(x.values, [0.01, 99.99])
    print(k, x.shape, q0, q1, flush=True)
    if q1 > 100:
        assert q0 >= 0
        x = np.log2(x.clip(lower=1))
    y = x.loc[x.index.intersection(ann.index)].dropna()
    z = y.groupby(ann.reindex(y.index)).median().T
    assert np.isfinite(z.values).all()
    pd.to_pickle((m.loc[z.index], z), Q / f"{k}.pkl")


if __name__ == "__main__":
    for k in sys.argv[2:]:
        globals()[sys.argv[1]]("GSE" + k)
