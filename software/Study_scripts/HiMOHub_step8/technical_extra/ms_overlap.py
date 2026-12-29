from stage import *
import pandas as pd, numpy as np, h5py

c1, c2 = "9d8318c46b29c1dfa4cf", "2096f8ec31e24d5a63d7"
units = [c1, c2]
d = []
for u in units:
    p = Path("../core/units") / u
    z = pd.read_pickle(p / "obs.pkl")
    a = np.load(p / "simple2.npz")["h"]
    z["h"] = a
    d.append(z)
fid = next(x["file_id"] for x in atlas if x["unit"] == c2)
cachep = ROOT.parent / ".cache" / fid
if cachep.with_suffix(".h5").exists():
    cachep = cachep.with_suffix(".h5")
x = d[0].merge(d[1], on="h", validate="1:1")
assert len(x) == 16046 and (x.arm_x.astype(str) == x.arm_y.astype(str)).all()
tab = (
    x.groupby(["donor_x", "donor_y"], observed=True)
    .size()
    .reset_index(name="n")
    .rename(columns={"donor_x": "donor", "donor_y": "linked_id"})
)
assert len(tab) == 9 and tab.donor.is_unique and tab.linked_id.is_unique
tab.to_csv("ms_donor_pairs.tsv", sep="\t", index=False)
print("match", x.qc_y.value_counts().to_dict(), fid)
with h5py.File(cachep, "r", locking=False) as z:
    g = z["obs"]
    print(g[g.attrs["_index"]].asstr()[:4])
    for k in ("suspension_type", "assay", "study", "sample"):
        if k in g:
            a = g[k]
            print(k, a["categories"].asstr()[:10] if isinstance(a, h5py.Group) else a[:4])
    with gzip.open(next(C / f for f in selected if f.startswith("7357eb")), "rt") as h:
        bh = h.readline().rstrip().split("\t")
        bc = g[g.attrs["_index"]].asstr()[:]
        assert len(bh) == len(set(bh)) == len(bc) == 17799 and set(bh) == set(bc)
        assert np.array_equal(np.array(bh)[x.row_x.to_numpy()], bc[x.row_y.to_numpy()])
        print(
            "all 17799 unique sample-barcode IDs identical, all 16046 molecular matches barcode confirmed"
        )
