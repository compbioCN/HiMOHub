"""Display and analysis groups of the reference selection, without altering the archive."""

import collections, colorsys, json, re
from functools import lru_cache
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
SRC = BASE.parent / "cellular_landscape/perstudy"
INDEX = json.loads((SRC / "subtype_index.json").read_bytes())
COLORS = INDEX["classes"].copy()


def name(t):
    return re.sub(r"^L\d+ · ", "", t).split(" · ")[0].strip()


# Keep the original atlas palette, assigning each further name a distinct shade.
allnames = sorted({name(r["label"]) for p in INDEX["projects"] for r in p["subtypes"]})
for j, t in enumerate(allnames):
    if t in COLORS:
        continue
    rgb = colorsys.hls_to_rgb(
        (j * 0.61803398875 + 0.56) % 1,
        (0.46, 0.65, 0.38, 0.56, 0.71)[j % 5],
        (0.62, 0.47, 0.69)[j % 3],
    )
    COLORS[t] = "#%02X%02X%02X" % tuple(round(x * 255) for x in rgb)
assert len(set(COLORS.values())) == len(COLORS)


@lru_cache(260)
def original(i):
    f = json.loads((SRC / "data" / str(i) / "info.json").read_bytes())["fields"]
    for x, tag in zip(f["subtype"], INDEX["projects"][i]["subtypes"], strict=True):
        x.update(tag)
    return f


@lru_cache(780)
def get(i, level):
    values = original(i)[level]
    groups = {}
    for j, r in enumerate(values):
        t = name(r["label"])
        key = r.get("key", f"L{j + 1}" if level == "local" else t)
        v = groups.setdefault(t, dict(label=t, n=0, color=COLORS[t], keys=[]))
        v["keys"].append(key)
        v["n"] += r["n"]
    rows = list(groups.values())
    if level != "lineage":
        rows.sort(key=lambda x: -x["n"])
    index = {r["label"]: j for j, r in enumerate(rows)}
    m = np.array([index[name(r["label"])] for r in values], dtype=np.int32)
    m.setflags(write=False)
    return rows, m


def rows(i, level):
    return get(int(i), level)[0]


def mapping(i, level):
    return get(int(i), level)[1]


if __name__ == "__main__":
    for k in ("local", "lineage", "subtype"):
        print(k, rows(30, k)[:3], len(rows(30, k)), flush=True)
        total = sum(sum(r["n"] for r in rows(i, k)) for i in range(260))
        assert total == 23031807
        print(
            k,
            sum(len(mapping(i, k)) for i in range(260)),
            sum(len(rows(i, k)) for i in range(260)),
            total,
        )
