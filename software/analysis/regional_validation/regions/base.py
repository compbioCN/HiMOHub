from pathlib import Path
import pandas as pd, numpy as np, json, gzip, io, re, sys

D = Path(__file__).resolve().parent
R = D.parents[1]
O = D / "public"
C = D / "private"
G = R / "source_registry/tables"
rd = pd.read_table
if __name__ == "__main__":
    f = rd(G / "manifest.tsv", dtype=str).fillna("")
    f.to_pickle(C / "manifest.pkl")
    geo = rd(G / "geo_samples.tsv.gz", dtype=str).fillna("")
    geo["id"] = geo.project.str.split("/").str[-1].str.replace("GSE", "")
    geo.to_pickle(C / "geo.pkl")
else:
    geo = pd.read_pickle(C / "geo.pkl")
    f = pd.read_pickle(C / "manifest.pkl")


def meta(k):
    m = geo[geo.id.eq(str(k))].set_index("sample_id").copy()
    cols = pd.DataFrame(
        [
            dict([i.split(": ", 1) for i in json.loads(row) if ": " in i])
            for row in m.characteristics_json
        ],
        index=m.index,
    ).fillna("")
    assert m.index.is_unique
    return m[["title", "tissue", "source_name", "platform"]].join(cols.add_prefix("m_"))


def show(k):
    m = meta(k)
    print(
        k,
        len(m),
        "; ".join(str(v) + "(" + str(m[v].nunique()) + ")" for v in m),
        m.iloc[0].to_dict(),
    )


def files(k):
    return f[f.name.str.startswith(f"GSE{k}_")]


def file(k):
    return files(k).query("name.str.endswith('_series_matrix.txt.gz')", engine="python").path.item()
