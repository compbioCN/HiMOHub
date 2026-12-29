from pathlib import Path
import numpy as np, pandas as pd, csv, json, gzip, glob

D = Path(__file__).resolve().parent
W = D.parent
P = D / "private"
O = D / "public"


def geo(k):
    rows = [
        v
        for v in csv.reader(gzip.open(next(P.glob(f"*{k}_series*")), "rt"), delimiter="\t")
        if v and v[0].startswith("!Sample_")
    ]
    m = pd.DataFrame(
        {x[0][8:]: x[1:] for x in rows if not x[0].startswith("!Sample_characteristics")}
    )
    y = pd.DataFrame(
        [
            dict(v.split(": ", 1) for v in z if ": " in v)
            for z in zip(*[x[1:] for x in rows if x[0].startswith("!Sample_characteristics")])
        ]
    )
    x = pd.concat([m[["title", "geo_accession"]], y], axis=1)
    x["name"] = x.title.str.split().str[0].str.strip()
    assert x.name.is_unique
    return x.set_index("name")


def counts(k):
    m = geo(k)
    path = next(P.glob(f"GSE{k}_*counts*.gz"))
    e = pd.read_csv(path, index_col=0, sep="\t" if k == "278888" else ",")
    print(
        k, len(m), e.shape, len(m.index.intersection(e.columns)), len(e.columns.difference(m.index))
    )
    assert e.columns.is_unique and e.index.is_unique and not len(m.index.difference(e.columns))
    e = e[m.index]
    en = (
        pd.read_table(W.parent / "reference_atlas/core/ensembl.tsv")
        .drop_duplicates("id", keep=False)
        .set_index("id")
        .gene
    )
    assert e.min().min() >= 0 and e.sum().min() > 0 and not e.isna().any().any()
    y = np.log2(1 + e.groupby(en).sum().div(e.sum()) * 1e6).T
    return m, y


def read():
    out = {}
    for k in ["278888", "115770", "192861", "292059"]:
        out[k] = counts(k)
    from core23.data import array

    mp = pd.read_table(W.parent / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
    m, g = array("119136", mp)
    for code, y, t in [
        ("119136", m, g),
        ("169360", *pd.read_pickle(W / "core23/private/study.pkl")["169360"]),
    ]:
        z = pd.DataFrame(
            [
                dict(u.split(": ", 1) for u in json.loads(v) if ": " in u)
                for v in t.characteristics_json
            ],
            index=t.index,
        )
        out[code] = z, y
    pd.to_pickle(out, P / "clean.pkl")


if __name__ == "__main__":
    read()
