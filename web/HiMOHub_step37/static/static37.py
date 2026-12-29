"""Read-only overlay for HiMOHub. No network, disk writes or rendering in HTTP requests."""

import json, zipfile, re, importlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
OLD = ROOT.parents[1] / "HiMOHub_step30"
PALETTE = json.loads((ROOT / "palette.json").read_text())


def _study(i):
    i = int(i)
    if not 0 <= i < 260:
        raise ValueError("Unknown atlas study.")
    return i


def _choose(p, q):
    return p if p.is_file() else q


def brief(i, ext):
    if ext not in ("png", "pdf"):
        raise ValueError("Invalid figure format.")
    i = _study(i)
    f = Path("index/study") / f"{i}.{ext}"
    return _choose(CACHE / f, OLD / f) if (CACHE / "index/study" / f"{i}.ok").is_file() else OLD / f


def visual(i):
    f = Path("visual30") / f"{_study(i)}.zip"
    return _choose(CACHE / f, OLD / f)


def networks(i):
    f = Path("extra31") / str(_study(i)) / "networks.pdf"
    return _choose(CACHE / f, OLD / "extra31/data" / str(i) / "networks.pdf")


def section(k):
    if not isinstance(k, str) or not re.fullmatch("[a-zA-Z0-9_\\-]+", k):
        raise ValueError("Invalid section ID.")
    return _choose(
        CACHE / "spatial31" / k / "section.pdf", OLD / "spatial31/data" / k / "section.pdf"
    )


def _chunks(p):
    with p.open("rb") as f:
        while b := f.read(131072):
            yield b


def install(assets30, service_sp31, service_ex31=None):
    """Call once in a new worker. Supply an imported module for the optional third argument."""
    if getattr(assets30, "_palette37", False):
        return
    ex = service_ex31 or importlib.import_module("service_ex31")
    old_file, old_inventory, old_download = assets30.file, assets30.inventory, service_sp31.download

    def file(d):
        if d.get("view") == "figures":
            return visual(assets30.uid(d))
        return old_file(d)

    def image(d):
        i = assets30.uid(d)
        name = d.get("name")
        if name not in assets30.index(i)["images"]:
            raise KeyError("Unknown figure.")
        with zipfile.ZipFile(visual(i)) as z:
            return z.read(name + ".png")

    def inventory():
        a = old_inventory()
        a["figures"] = {k: visual(k).stat().st_size for k in a["figures"]}
        return a

    def download(d):
        if d.get("view") != "pdf":
            return old_download(d)
        _, _, m = service_sp31.get(d)
        p = section(m["id"])
        if not p.is_file():
            raise ValueError("This export is being prepared.")
        return f"HiMOHub_{m['id']}_spatial.pdf", "application/pdf", _chunks(p)

    assets30.file = file
    assets30.image = image
    assets30.inventory = inventory
    service_sp31.download = download
    ex.report = lambda i: _chunks(networks(i))
    assets30._palette37 = True
