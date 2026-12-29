"""Select verified study archives while preserving existing static37/asset APIs."""

from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def install(static37, assets30):
    if getattr(static37, "_labels204", False):
        return
    current = static37.visual
    entries = json.loads((HERE / "changes204.json").read_bytes())
    paths = {}
    for row in entries:
        i = static37._study(row["id"])
        path = HERE / "visual42" / f"{i}.zip"
        if i in paths or path.stat().st_size != row["bytes"]:
            raise ValueError("Invalid inventory of revised study archives.")
        paths[i] = path
    # assets30.file(), image() and index() read static37.visual at request time.
    # The inventory was materialized during startup, so refresh just the sizes.
    catalog = assets30.inventory()
    sizes = dict(catalog["figures"])
    sizes.update({str(i): p.stat().st_size for i, p in paths.items()})

    def visual(i):
        i = static37._study(i)
        return paths[i] if i in paths else current(i)

    static37.visual = visual
    assets30.inventory = lambda: dict(catalog, figures=sizes)
    assets30.index.cache_clear()
    static37._labels204 = True
