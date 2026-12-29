"""Score GSE282122 using corrected log2(1+CPM) measured from raw UMI counts."""

from core import *

V = R / "regional_validation"
t = pd.read_pickle(V / "follow/private/gut.pkl").drop(
    columns=["Local", "S100", "Early", "Tcell", "Joint"]
)
x = pd.read_pickle(D.parent / "phenotype/private/UMI.pkl")
assert t.index.equals(x.index) and len(t) == 204
assert x.columns.is_unique
assert t.keep.sum() == 710486 and ((t.inflammation == "Inflamed") == t.f).all()
reference_atlas = np.load(R / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
assert (
    (np.searchsorted(reference_atlas, t.start) == t.a).all()
    and (np.searchsorted(reference_atlas, t.stop) == t.b).all()
    and ((t.b - t.a) == t.keep).all()
)
panels.pop("Keratin")
for k, gg in panels.items():
    used = [g for g in gg if g in x and x.loc[t.treatment == "Pre", g].std() > 0]
    print(k, len(used), "available of", len(gg), used)
    assert np.isfinite(x[used]).all().all()
t = t.join(scores(x, t.index[t.treatment.eq("Pre")]))
assert np.isfinite(t[list(panels) + ["Joint"]]).all().all()
print(t.groupby("treatment")[["Local", "S100", "Early", "Tcell", "Joint"]].mean())
t.to_pickle(Q / "gut.pkl")
