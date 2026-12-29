"""Export aggregate expression references to allow an independent score reconstruction."""

from extract import genes, paths, blood, blood0, files
from read import *


def run():
    t, x, m, y, u = pd.read_pickle(P / "inputs.pkl")
    ref = m.groupby("pid").nancy.transform("count").eq(0)
    g = pd.read_table(O / "Clinical28_genes.tsv", keep_default_na=False)
    en = (
        pd.read_table(R / "reference_atlas/core/ensembl.tsv")
        .drop_duplicates("gene", keep=False)
        .set_index("gene")
        .id
    )
    rows = []
    for src, h in [
        ("IBDome log2(1+TPM)", x),
        ("MSCCR log2(1+CPM)", y.loc[ref]),
        ("Blood log2(1+CPM)", u.loc[u.index.isin(m.loc[ref, "pid"])]),
    ]:
        for row in g.itertuples():
            if src.startswith("Blood") and row.panel != "S100":
                continue
            d = h[row.genes.split("|")]
            a = ((d - d.mean()) / d.std(ddof=0)).mean(axis=1)
            for k in d:
                rows.append(
                    [
                        src,
                        row.version,
                        row.panel,
                        k,
                        en[k],
                        len(d),
                        d[k].mean(),
                        d[k].std(ddof=0),
                        a.mean(),
                        a.std(ddof=0),
                    ]
                )
    pd.DataFrame(
        rows,
        columns="reference version panel symbol ensembl samples gene_mean gene_sd panel_mean panel_sd".split(),
    ).to_csv(O / "Clinical28_reference.tsv", sep="\t", index=False, float_format="%.16g")
    out = []
    for file in [*files, blood0]:
        study = file.split("_")[0]
        sub = "matrix" if "matrix" in file else "suppl"
        path = paths.get(file, P / file)
        sha = hashlib.sha256(path.read_bytes()).hexdigest()
        if file in files:
            assert sha == files[file]
        out.append(
            [
                study,
                file,
                sha,
                f"https://ftp.ncbi.nlm.nih.gov/geo/series/{study[:-3]}nnn/{study}/{sub}/{file}",
            ]
        )
    save(pd.DataFrame(out, columns=["study", "file", "sha256", "url"]), "sources")


if __name__ == "__main__":
    run()
