from base import *
import h5py, numpy as np

for t in ["5f1c37", "94c01a"]:
    p = Path(os.environ["SC_CACHE"]) / (t + ".h5ad")
    if not p.exists():
        continue
    with h5py.File(p, "r") as f:
        print(
            t,
            list(f.keys()),
            list(f["obs"].keys()),
            list(f["var"].keys())[:10],
            list(f.get("layers", {}).keys()),
            "raw/X" in f,
        )
        for k in f["obs"]:
            d = f["obs/" + k]
            if not isinstance(d, h5py.Dataset) and "categories" in d:
                print(k, len(d["categories"]), list(d["categories"][:4]).__str__()[:110])
        for k in ("X", "raw/X"):
            if k not in f:
                continue
            print(k, dict(f[k].attrs), f[k]["data"][:5])
