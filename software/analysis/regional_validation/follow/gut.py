from core import *

F = R / "reference_atlas"
C = R / "holdout_studies/perstudy"
u = pd.read_table(C / "units.tsv")
u = u[u.project.eq("GEO/GSE282122")].copy()
mask = np.load(F / "release/analysis_rows.npy", mmap_mode="r")
u["unit_id"] = u.matrix.str.split("/").str[2]
meta = pd.read_table(F / "rescue/ibd_unit_map.tsv").set_index("unit_id")
assert meta.index.is_unique and u.unit_id.isin(meta.index).all()
u = u.join(meta, on="unit_id")
n = (C / "genes.txt").read_text().splitlines()
panels.pop("Keratin")
g = sum(panels.values(), [])
ix = np.array([n.index(t) for t in g])
data = []
for r in u.itertuples():
    start, stop = np.searchsorted(mask, [r.start, r.stop])
    assert (start, stop, stop - start) == (r.a, r.b, r.keep)
    if r.keep == 0:
        continue
    # Reuse the named-selection count sums made by perstudy/matrix.py.
    c = C / "data" / str(r.id) / str(r.Index) / "stats.npz"
    a = np.load(c)["s"]
    assert len(a) == len(n)
    data.append([r.Index, a.sum(), *a[ix]])
h = pd.DataFrame(data, columns=["i", "depth", *g]).set_index("i")
t = u.loc[h.index].copy()
assert t.keep.sum() == 746981
t = t[t.arm == "case"].copy()
h = h.loc[t.index]
t["f"] = t.inflammation.eq("Inflamed") * 1
print(
    len(t),
    t.keep.sum(),
    t.donor.nunique(),
    t.groupby(["donor", "treatment", "site"]).size().value_counts(),
)
y = np.log2(h[g].div(h.depth, axis=0) * 1e6 + 1)
t = t.join(scores(y, t[t.treatment == "Pre"].index))
t.to_pickle(Q / "gut.pkl")
print(t.groupby(["donor", "treatment"]).f.nunique().unstack().value_counts())
