from counts24 import *
import sys, gzip

sys.path.insert(0, str(R / "program_catalog/tissue"))
from source import load

g = load("genes80")
g = g[
    (g.model == "main")
    & (g.strict_support == 1)
    & (g.h4 >= 0.8)
    & (g.cell_class.isin(["Plasma", "Myeloid", "T", "Mesenchymal"]))
].copy()
print(g.groupby(["cell_class", "trait"]).gene.nunique(), flush=True)
print({k: z.cell_label.unique() for k, z in g.groupby("cell_class")}, flush=True)
g.to_pickle(Q / "genetics.pkl")
tf = pd.read_table(W / "cellstate/dorothea_hs.tsv").query('confidence in ["A","B"]')
s = pd.read_table(W / "cells23/public/Cell23_genes.tsv").genes.str.split("|").sum()
allg = (
    set(g.gene.dropna())
    | set(tf.target)
    | set(tf.tf)
    | set(s)
    | set(["CCR6", "FOLR2", "CD163", "TNFRSF17", "CD38"])
)
src = pd.read_pickle(W / "regions/private/manifest.pkl")
file0 = src[src.name.str.contains("GSE185061_Protect", regex=False)].path.item()
a0 = pd.read_table(R / "assay_comparisons/methyl/autosome.tsv").set_index("probe")
a0 = a0[a0.symbol.isin(allg)]
keep = set(a0.index)
m0, old, c0 = pd.read_pickle(W / "multi22/private/uc.pkl")
data = {}
with gzip.open(file0, "rb") as f:
    keys = f.readline().decode().strip().replace('"', "").split("\t")
    assert set(m0.index) == set(keys)
    for i, l in enumerate(f):
        v = l.split(b"\t", 1)[0].decode()
        if v in keep:
            data[v] = np.array(
                [
                    q.strip() if q.strip() not in (b"", b"NA") else b"nan"
                    for q in l.split(b"\t")[1:]
                ],
                dtype=float,
            )
        if i % 150000 == 0:
            print(i, len(data), flush=True)
m = pd.DataFrame(data, index=keys).loc[m0.index].dropna(axis=1)
assert m.min().min() >= 0 and m.max().max() <= 1
shared = m.columns.intersection(old.columns)
assert len(shared) > 30
np.testing.assert_allclose(m[shared], old[shared])
print("matrix", m.shape, flush=True)
pd.to_pickle((m0, m, a0.loc[m.columns]), Q / "meth.pkl")
