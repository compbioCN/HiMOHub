from helpers import *
import json
from scipy.ndimage import gaussian_filter

pop = here9 / "population"


def arr(n):
    return np.load(pop / (n + ".npy"), mmap_mode="r")


assert np.array_equal(
    arr("archive_row"),
    np.load(here9.parents[1] / "reference_atlas/release/analysis_rows.npy", mmap_mode="r"),
)
u = arr("X_umap_within")
l = arr("lineage")
m = arr("modality")
names = json.loads((pop / "categories.json").read_text())
out = []
rows = []
for k in ["T", "MonoMac", "Endothelial", "Fibroblast", "Mural"]:
    j = l == names["lineage"].index(k)
    z = u[j]
    d = m[j]
    print(k, len(z), np.isfinite(z).all())
    lo = z.min(0)
    hi = z.max(0)
    for typ in ["cell", "nucleus"]:
        ix = d == names["modality"].index(typ)
        t = z[ix]
        h = np.histogram2d(t[:, 1], t[:, 0], bins=900, range=np.c_[lo, hi][::-1])[0]
        assert int(h.sum()) == len(t)
        out.append(gaussian_filter(h, 2.8).astype("float32"))
        rows.append([k, typ, len(t), *lo, *hi])
np.savez_compressed(here / "density.npz", x=np.stack(out))
put(pd.DataFrame(rows, columns="lineage mode profiles xmin ymin xmax ymax".split()), "density")
