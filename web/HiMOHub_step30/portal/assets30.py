"""Static study figures, data products and optional precomputed Seurat files."""

from pathlib import Path
import zipfile, json
from functools import lru_cache

W = Path(__file__).resolve().parents[1]


def uid(d):
    i = int(d.get("id", "-1"))
    if not 0 <= i < 260:
        raise ValueError("Unknown atlas study.")
    return i


@lru_cache(maxsize=260)
def index(i):
    f = W / "visual30" / f"{i}.zip"
    with zipfile.ZipFile(f) as z:
        r = json.loads(z.read("manifest.json"))
        r["images"] = [a[:-4] for a in z.namelist() if a.endswith(".png")]
        return r


def image(d):
    i = uid(d)
    name = d.get("name")
    if name not in index(i)["images"]:
        raise KeyError
    with zipfile.ZipFile(W / "visual30" / f"{i}.zip") as z:
        return z.read(name + ".png")


def inventory():
    visual = {}
    for i in range(260):
        f = W / "visual30" / f"{i}.zip"
        if f.is_file():
            visual[str(i)] = f.stat().st_size
    if (W / "sc30/seurat_service30.py").exists():
        import seurat_service30

        rd = seurat_service30.status()
    else:
        rd = {}
    return dict(
        figures=visual, seurat=rd, formats={k: seurat_service30.path(k).suffix[1:] for k in rd}
    )


def file(d):
    i = uid(d)
    if d.get("view") == "figures":
        return W / "visual30" / f"{i}.zip"
    if d.get("view") == "seurat":
        if not (W / "sc30/seurat_service30.py").is_file():
            raise KeyError
        import seurat_service30 as se

        f = se.path(i)
        if not f:
            raise KeyError
        return Path(f)
    raise KeyError
