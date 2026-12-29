"""Resolve same-person GEO sets and extract frozen programs."""

from pathlib import Path
import gzip, re, json, io
import numpy as np, pandas as pd

W = Path(__file__).resolve().parent
R = W.parents[1]
C = W / "data"
P = W / "public"
G = R / "source_registry/tables"
read = pd.read_table
f = read(G / "manifest.tsv", dtype=str).fillna("")
geo = read(G / "geo_samples.tsv.gz", dtype=str).fillna("")


def file(n):
    m = f[f.name.eq(n)]
    assert len(m) == 1
    return m.iloc[0].path


panels = {
    r.panel: r.genes.split(", ")
    for r in read(R / "clinical_validation/clinical/public/Markers.tsv").itertuples()
}
keep = set(
    sum(panels.values(), [])
    + ["JAK2", "KSR1", "LYZ", "IFI44L", "MX1", "OAS1", "IFI6", "IL1B", "IL1RN", "S100A8", "FCN1"]
)
am = read(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
am = am[am.symbol.isin(keep)]
old = ["GSE148871", "GSE148877", "GSE133028", "GSE138266", "GSE194078", "GSE266616", "GSE282122"]
prev = geo[geo.project.str.split("/").str[-1].isin(old)]
audit = []
h = []
for k in ("119314", "104468", "124180", "71370", "100833"):
    m = geo[geo.project.eq("GEO/GSE" + k)].copy().set_index("sample_id")
    cols = pd.DataFrame(
        [
            dict([i.split(": ", 1) for i in json.loads(row) if ": " in i])
            for row in m.characteristics_json
        ],
        index=m.index,
    ).fillna("")
    assert m.index.is_unique
    assert not set(m.index) & set(prev.sample_id)
    assert not ((set(m.biosample) - {""}) & set(prev.biosample))
    m = m[["title", "tissue", "source_name", "platform"]].join(cols.add_prefix("m_"))
    if k == "124180":
        X = read(file("GSE124180_gene_count_table.tsv.gz"), skiprows=[1], index_col=0).dropna(
            axis=1, how="all"
        )
        assert X.index.is_unique and set(X.columns) == set(m.title) and (X >= 0).all().all()
        X = np.log2(1 + X * 1e6 / X.sum())
        X = X.rename(columns=dict(zip(m.title, m.index)))
        en = (
            read(R / "reference_atlas/core/ensembl.tsv")
            .drop_duplicates("gene", keep=False)
            .drop_duplicates("id", keep=False)
            .set_index("id")
            .gene
        )
        X.index = X.index.map(en)
        X = X[X.index.isin(keep)].T
        ng = dict.fromkeys(X.columns, 1)
    else:
        p = m.platform.unique().item()
        mp = am[am.platform.eq(p)].set_index("feature").symbol
        if k == "71370":
            mp = (
                read(R / "reference_atlas/core/ensembl.tsv")
                .drop_duplicates("gene", keep=False)
                .drop_duplicates("id", keep=False)
                .set_index("id")
                .gene
            )
            mp = mp[mp.isin(keep)]
            mp.index = mp.index + "_at"
        assert mp.index.is_unique
        with gzip.open(file(f"GSE{k}_series_matrix.txt.gz"), "rb") as stream:
            for line in stream:
                if line.startswith(b"!series_matrix_table_begin"):
                    break
                if line.startswith(
                    (
                        b"!Series_overall_design",
                        b"!Series_summary",
                        b"!Sample_data_processing",
                        b"!Series_pubmed_id",
                    )
                ):
                    h.append(
                        [
                            k,
                            line.decode().strip().split("\t")[0],
                            line.decode().strip().split("\t")[1],
                        ]
                    )
            records = [next(stream)]
            lookup = set(b'"' + a.encode() + b'"' for a in mp.index)
            for line in stream:
                if line.split(b"\t", 1)[0] in lookup:
                    records.append(line)
        E = read(io.BytesIO(b"".join(records)), index_col=0)
        assert set(E.columns) == set(m.index) and E.index.is_unique
        ng = mp.loc[E.index].value_counts().to_dict()
        E.to_pickle(C / f"probe{k}.pkl")
        mp.loc[E.index].to_csv(C / f"map{k}.tsv", sep="\t")
        X = E.groupby(mp).median().T
    for key, panel in panels.items():
        for gene in panel:
            audit.append(
                dict(
                    study="GSE" + k,
                    panel=key,
                    gene=gene,
                    measured_features=ng.get(gene, 0),
                    complete=int(gene in X and X[gene].notna().all()),
                )
            )
    print(
        k,
        X.shape,
        [(v, [z for z in panel if z not in X]) for v, panel in panels.items()],
        np.sum(X.isna().values),
        flush=True,
    )
    pd.to_pickle((m, X.loc[m.index]), C / f"{k}.pkl")
pd.DataFrame(audit).to_csv(P / "coverage.tsv", sep="\t", index=False)
pd.DataFrame(h, columns=["study", "field", "value"]).to_csv(
    C / "metadata.tsv", sep="\t", index=False
)
