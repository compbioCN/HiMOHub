"""Read-only crosswalk between public project labels and the atlas annotations."""

from functools import lru_cache
import json
from pathlib import Path
import operator
import re

HERE = Path(__file__).resolve().parent
LEVELS = ("local", "lineage", "subtype")


@lru_cache(maxsize=1)
def _data():
    return json.loads((HERE / "overlap.json").read_bytes())


def _idx(value, size):
    if isinstance(value, str) and re.fullmatch("[0-9]{1,6}", value):
        value = int(value)
    if isinstance(value, bool):
        raise ValueError("Invalid group index")
    try:
        value = operator.index(value)
    except TypeError:
        raise ValueError("Invalid group index") from None
    if not 0 <= value < size:
        raise ValueError("Invalid group index")
    return value


def lookup(i, level, index):
    """Return fresh marginals and positive intersections for one selected group."""
    if level not in LEVELS:
        raise ValueError("Unknown annotation level")
    src = _data()
    i = _idx(i, len(src))
    item = src[i]
    j = LEVELS.index(level)
    index = _idx(index, len(item[level]))
    label, n = item[level][index]
    result = dict(
        id=i, project=item["project"], n=item["n"], level=level, index=index, label=label, count=n
    )
    marginals = [[0] * len(item[k]) for k in LEVELS]
    for row in item["joint"]:
        if row[j] == index:
            for t, bins in enumerate(marginals):
                bins[row[t]] += row[-1]
    for t, key in enumerate(LEVELS):
        result[key] = sorted(
            ([r, *item[key][r], s] for r, s in enumerate(marginals[t]) if s),
            key=lambda r: (-r[3], r[0]),
        )
    return result
