from common import *
import shutil, h5py

for t in ["peaksXcells"]:
    (r,) = [r for r in files("243917") if t in r["name"]]
    dest = cache / (t + ".h5ad")
    if not dest.exists():
        with op(r, "rb") as a, dest.open("wb") as b:
            shutil.copyfileobj(a, b, 1024 * 1024)
    with h5py.File(dest, "r", locking=False) as f:
        print(
            t,
            list(f["obs"])[:55],
            list(f["var"])[:8],
            dict(f["X"].attrs),
            list(f.get("layers", [])),
        )
        for name in ("obs", "var"):
            o = f[name]
            print(o[o.attrs.get("_index", "_index")][:3])
        for k in f["obs"]:
            ob = f["obs"][k]
            if isinstance(ob, h5py.Group) and "categories" in ob and len(ob["categories"]) < 40:
                print(k, ob["categories"][:20])
