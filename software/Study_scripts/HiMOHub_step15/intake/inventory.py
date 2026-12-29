from pathlib import Path
import os, pandas as pd, numpy as np, re

here = Path(__file__).resolve().parent
root = here.parents[1]


def pull():
    t = root / "HiMOHub_phase1/tables"
    studies = pd.read_table(
        root / "HiMOHub_step14/release/Study_directory.tsv", keep_default_na=False
    )
    eligible = studies[
        (studies.access == "registration")
        & ~studies.assay.isin(["sc/snRNA", "ChIP", "ATAC", "DNA methylation", "GWAS"])
    ]
    f = pd.read_table(t / "manifest.tsv", keep_default_na=False)
    f = f.assign(project=f.projects.str.split("|", regex=False)).explode("project")
    f = f.merge(eligible[["idx", "project", "assay"]], on="project")
    f = f.merge(
        pd.read_table(t / "file_index.tsv", keep_default_na=False)[
            ["file_id", "disposition", "normalized_relative"]
        ],
        on="file_id",
    )
    f["expected_bytes"] = f.expected_bytes.astype("int64")
    f["ext"] = (
        f.name.str.lower().str.replace(".gz", "", regex=False).str.split(".").str[-1].str[:20]
    )
    f["excluded"] = f.ext.isin(["bw", "bed", "bigwig", "bigbed", "dcc", "rcc", "mtx", "h5", "bb"])
    f.to_csv(here / "files.tsv", sep="\t", index=False)
    return f


def files():
    return pd.read_table(here / "files.tsv", keep_default_na=False)


if __name__ == "__main__":
    f = pull()
    print(f.shape, f.idx.nunique(), f.columns)
    print(f.groupby(["category", "excluded"]).agg(n=("idx", "size"), projects=("idx", "nunique")))
    for tag, g in f[(f.category == "result") & ~f.excluded].groupby("assay"):
        print(
            tag,
            g.idx.nunique(),
            g.expected_bytes.sum() // 10**6,
            "MB",
            g.ext.value_counts().to_dict().__str__()[:140],
        )
