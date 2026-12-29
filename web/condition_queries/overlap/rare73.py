"""Real coordinates for named groups absent from the deterministic 30k study preview."""

from functools import lru_cache
import json
from pathlib import Path
import operator
import re

ROOT = Path(__file__).resolve().parent
LEVELS = ("local", "lineage", "subtype")


def _int(value):
    if isinstance(value, str) and re.fullmatch("[0-9]{1,6}", value):
        value = int(value)
    if isinstance(value, bool):
        raise ValueError("Invalid annotation group")
    try:
        value = operator.index(value)
    except TypeError:
        raise ValueError("Invalid annotation group") from None
    if value < 0:
        raise ValueError("Invalid annotation group")
    return value


@lru_cache(maxsize=1)
def _index():
    return json.loads((ROOT / "rare.json").read_bytes())


def points(i, level, index):
    """Return only x and y for a zero-preview group, None for an already represented one."""
    i = _int(i)
    index = _int(index)
    if level not in LEVELS:
        raise ValueError("Invalid annotation level")
    records = _index()
    if i >= len(records) or index >= len(records[i][level]):
        raise ValueError("Invalid annotation group")
    item = records[i][level][index]
    return None if item is None else dict(x=item["x"].copy(), y=item["y"].copy())


def build():
    import numpy as np
    from collections import Counter
    from build import confirm_selection, indices, SINGLE_CELL, save

    preview = json.loads((ROOT.parent / "preview.json").read_bytes())
    groups = json.loads((ROOT / "overlap.json").read_bytes())
    units = indices()
    assert len(preview) == len(groups) == 260
    output = []
    total = 0
    missed = 0
    unique = 0
    count = Counter()
    profiles = Counter()
    sizes = Counter()
    projects = []
    by_level = {k: [] for k in LEVELS}
    extremes = {k: [] for k in LEVELS}
    outside = Counter()
    outside_unique = 0
    ranges = {"x": [float("inf"), -float("inf")], "y": [float("inf"), -float("inf")]}
    for i, (p, g) in enumerate(zip(preview, groups, strict=True)):
        path = SINGLE_CELL / "markers/data" / str(i)
        info = json.loads((path / "info.json").read_bytes())
        n = p["n"]
        take = min(n, 30000)
        assert p["shown"] == take and n == g["n"] == info["n"] and i == g["id"] == info["id"]
        assert info["project"] == g["project"]
        confirm_selection(path, n, units[i])
        sample = (
            np.sort(np.random.default_rng(101 + i).choice(n, take, replace=False))
            if take < n
            else np.arange(n)
        )
        result = {}
        miss = set()
        cropped = set()
        with np.load(path / "layout.npz", allow_pickle=False) as f:
            xy = {}
            if any(z[0] == 0 for level in LEVELS for z in p[level]):
                for key in ("x", "y"):
                    z = f[key]
                    assert z.shape == (n,) and np.isfinite(z).all()
                    plotted = z[sample].astype("d").round(4)
                    xy[key] = (z, float(plotted.min()), float(plotted.max()))
            for k in LEVELS:
                codes = f[k]
                refs = g[k]
                assert refs == [[item["label"], item["n"]] for item in info["fields"][k]]
                assert np.array_equal(np.bincount(codes), [t[1] for t in refs])
                bins = np.bincount(codes[sample], minlength=len(refs))
                assert np.array_equal(bins, [t[0] for t in p[k]])
                total += len(bins)
                result[k] = [None] * len(refs)
                selected = np.flatnonzero(bins == 0)
                if selected.size:
                    by_level[k].append(i)
                for index in selected.tolist():
                    label, size = refs[index]
                    rows = np.flatnonzero(codes == index)
                    assert (
                        0 < len(rows) == size
                        and not np.intersect1d(sample, rows, assume_unique=True).size
                    )
                    missed += 1
                    count[k] += 1
                    profiles[k] += size
                    sizes[size] += 1
                    miss.update(map(int, rows))
                    item = {}
                    for key, (z, left, right) in xy.items():
                        display = z[rows].astype("d").round(4)
                        assert len(display) == size and np.isfinite(display).all()
                        ranges[key][0] = min(ranges[key][0], float(display.min()))
                        ranges[key][1] = max(ranges[key][1], float(display.max()))
                        off = (display < left) | (display > right)
                        if off.any():
                            outside[k] += int(off.sum())
                            cropped.update(map(int, rows[off]))
                        item[key] = display.tolist()
                    assert set(item) == {"x", "y"}
                    result[k][index] = item
                    extremes[k].append((size, i, index, label))
        if miss:
            projects.append(i)
        outside_unique += len(cropped)
        unique += len(miss)
        output.append(result)
    assert sum(g["n"] for g in groups) == 23031807 and total == 21492
    assert missed == sum(count.values()) == 1235
    assert count["lineage"] == 167 and count["subtype"] == 1068 and count["local"] == 0
    assert max(sizes) == 131 and sum(profiles.values()) == 4293
    save("rare.json", output)
    _index.cache_clear()
    for i, (p, g) in enumerate(zip(preview, groups, strict=True)):
        for k in LEVELS:
            for j, (label, size) in enumerate(g[k]):
                values = points(i, k, j)
                if p[k][j][0]:
                    assert values is None
                else:
                    assert (
                        set(values) == {"x", "y"} and len(values["x"]) == len(values["y"]) == size
                    )
                    assert all(np.isfinite(z).all() for z in values.values())
                    assert values == output[i][k][j]
    for args in [
        (0, "invalid", 0),
        (260, "local", 0),
        (-1, "lineage", 0),
        (0, "subtype", -1),
        (30, "local", 6),
        (11, "subtype", True),
    ]:
        try:
            points(*args)
        except ValueError:
            continue
        raise AssertionError(args)
    stats = dict(
        projects=len(projects),
        groups=missed,
        queries=total,
        distinct_profiles=unique,
        across_levels=sum(profiles.values()),
        max_profiles=max(sizes),
        levels={
            k: dict(
                groups=count[k],
                profiles=profiles[k],
                projects=len(by_level[k]),
                largest=sorted(extremes[k], reverse=True)[:5],
            )
            for k in LEVELS
        },
        size_counts=dict(sorted(sizes.items())),
        ranges=ranges,
        distinct_outside_preview_bounds=outside_unique,
        outside_per_level_axis_counts=dict(outside),
        bytes=(ROOT / "rare.json").stat().st_size,
    )
    save("rare_verification.json", stats)
    print(json.dumps({k: v for k, v in stats.items() if k != "size_counts"}, indent=2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification checks")
    build()
