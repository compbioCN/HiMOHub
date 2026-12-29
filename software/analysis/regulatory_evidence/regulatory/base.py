from pathlib import Path
from scipy import sparse as sp, stats as st
import pandas as pd, numpy as np, sys
from portal import version15 as v

H = Path(__file__).resolve().parent
root = H.parents[1]
core = root / "program_discovery/discovery"
sys.path.append(str(root / "program_catalog/tissue"))
from source import load, file0


def read(f, **kw):
    return pd.read_table(f, low_memory=False, keep_default_na=False, **kw)


def save(d, k):
    d = pd.DataFrame(d)
    d.to_csv(H / (k + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return d


pkeys = ["0e5c75_ileum", "5e9d99_ileum", "fe4b89_ileal_epithelium", "8e47ed_ileal_mucosa"]


def donors(p):
    return read(core / "models" / (p + "__02.01__Epithelial.donors"))


def pairs():
    donors_by_p = {k: set(donors(k).donor) for k in pkeys}
    for i, k in enumerate(pkeys):
        for l in pkeys[:i]:
            print(k, l, len(donors_by_p[k] & donors_by_p[l]))


if __name__ == "__main__":
    pairs()
    genes80 = load("genes80")
    print(
        genes80.loc[
            genes80.gene.isin(["RFLNB", "CA2", "NUPR1", "CKB"]),
            ["gene", "cell_class", "h4", "gwas_p", "trait", "model"],
        ]
        .groupby(["gene", "cell_class", "trait", "model"])
        .h4.max()
        .head(13)
    )
    vr = read(core / "units.tsv.gz")
    for p in pkeys:
        d = donors(p)
        q = vr.loc[
            (vr.p == p) & (vr.sid.isin(d.sid)) & vr.cluster.str.startswith("Epithelial")
        ].copy()
        gene = read(core / "models" / (p + "__02.01__Epithelial.gene"))
        mat = sp.load_npz(core / "counts" / (p + ".npz")).tocsr()
        for g in ["CA2", "RFLNB", "NUPR1", "CCL20", "GSDMB", "CKB"]:
            j = gene.gene.tolist().index(g) if g in gene.gene.tolist() else -1
            q[g] = mat[q.id.astype(int).values, j].toarray().ravel() if j >= 0 else 0
        print(p, d.dx.value_counts().to_dict(), pd.crosstab(d.dx, d.inflammation).to_dict())
        print(
            q.groupby("cluster")[["dn", "CA2", "RFLNB", "NUPR1", "CCL20", "GSDMB", "CKB"]]
            .sum()
            .to_string()
        )
