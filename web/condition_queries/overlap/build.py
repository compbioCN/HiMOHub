"""Recompute exact annotation intersections, one reference atlas-selected study at a time."""

import csv, json, os, resource, time
from pathlib import Path
from collections import defaultdict, Counter

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from overlap73 import HERE, LEVELS

ROOT = HERE.parents[1]
REFERENCE_ATLAS = ROOT / "reference_atlas/release"
SINGLE_CELL = ROOT / "single_cell"
UNITS = ROOT / "cellular_landscape/perstudy/units.tsv"


def indices():
    units = defaultdict(list)
    with UNITS.open() as f:
        end = 0
        for unit, x in enumerate(csv.DictReader(f, delimiter="\t")):
            if not int(x["keep"]):
                continue
            i, o, a, b = (int(x[k]) for k in ("id", "local", "a", "b"))
            assert end == a and a < b
            end = b
            units[i].append((unit, o, a, b))
    assert end == 23031807 and set(units) == set(range(260))
    return units


def confirm_selection(path, n, units):
    """Verify every single-cell profile against the approved integer row list."""
    rows8 = np.load(REFERENCE_ATLAS / "analysis_rows.npy", mmap_mode="r", allow_pickle=False)
    assert rows8.shape == (23031807,)
    with np.load(path / "cell.npz", allow_pickle=False) as z:
        rows, u = z["row"], z["unit"]
    assert rows.shape == u.shape == (n,)
    pos = 0
    for unit, o, a, b in sorted(units, key=lambda x: x[1]):
        assert o == pos
        pos += b - a
        assert np.array_equal(rows[o:pos], rows8[a:b])
        assert np.all(u[o:pos] == unit)
    assert pos == n


def study(i, units, names, modality):
    folder = SINGLE_CELL / "markers/data" / str(i)
    info = json.loads((folder / "info.json").read_bytes())
    assert info["id"] == i
    n = info["n"]
    confirm_selection(folder, n, units)
    out = dict(id=i, project=info["project"], n=n)
    for k in LEVELS:
        items = [[r["label"], r["n"]] for r in info["fields"][k]]
        assert items == names[i, k]
        assert sum(row[1] for row in items) == n
        assert len(items) == len({label for label, _ in items})
        out[k] = items
    shape = tuple(len(out[k]) for k in LEVELS)
    with np.load(folder / "layout.npz", allow_pickle=False) as f:
        a, b, s = (f[k] for k in LEVELS)
        types = f["modality"]
    for array, size in zip((a, b, s), shape):
        assert (
            array.shape == (n,)
            and array.dtype.kind in "iu"
            and array.min() >= 0
            and array.max() < size
        )
    assert types.shape == (n,)
    tp = info["fields"]["modality"]
    assert np.array_equal(np.bincount(types), [r["n"] for r in tp])
    for r in tp:
        modality[r["label"]] += r["n"]
    size = int(np.prod(shape))
    total = np.zeros(size, dtype="int64")
    for start in range(0, n, 65536):
        chunk = slice(start, start + 65536)
        code = a[chunk].astype("int64") * shape[1] + b[chunk]
        code = code * shape[2] + s[chunk]
        total += np.bincount(code, minlength=size)
    total = total.reshape(shape)
    assert int(total.sum()) == n
    for j, k in enumerate(LEVELS):
        margins = total.sum(axis=tuple(v for v in range(3) if v != j))
        assert margins.tolist() == [r[1] for r in out[k]]
    coords = np.argwhere(total)
    vals = total[tuple(coords.T)]
    out["joint"] = np.column_stack((coords, vals)).tolist()
    # Independent check against the earlier published composition table.
    posted = json.loads((SINGLE_CELL / "by_study" / f"{i}.json").read_bytes())
    assert posted["n"] == n and posted["counts"]["project"] == out["project"]
    restored = [[out[k][j][0] for k, j in zip(LEVELS, row)] + [row[-1]] for row in out["joint"]]
    assert sorted(restored) == sorted(posted["rows"])
    return out


def save(name, obj):
    target = HERE / name
    tmp = target.with_suffix(".part")
    tmp.write_text(
        json.dumps(obj, ensure_ascii=False, separators=(",", ":"), allow_nan=False) + "\n"
    )
    tmp.replace(target)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    started = time.monotonic()
    selection = json.loads((REFERENCE_ATLAS / "analysis_counts.json").read_bytes())
    units = indices()
    names = defaultdict(list)
    for i, k, label, n in json.loads((SINGLE_CELL / "gene_index/labels.json").read_bytes()):
        names[i, k].append([label, n])
    assert len(names) == 780 and sum(map(len, names.values())) == 21492
    modality = Counter()
    records = []
    for i in range(260):
        records.append(study(i, units[i], names, modality))
        if i % 50 == 49:
            print(i + 1, flush=True)
    assert sum(r["n"] for r in records) == selection["profiles"] == 23031807
    assert dict(modality) == selection["modality"] == dict(cell=18770949, nucleus=4260858)
    assert (
        len({name for row in records for name, _ in row["lineage"]}) == selection["lineages"] == 33
    )
    assert (
        len({name for row in records for name, _ in row["subtype"]})
        == selection["display_names"]
        == 176
    )
    save("overlap.json", records)
    audit = dict(
        studies=len(records),
        profiles=sum(r["n"] for r in records),
        modality=dict(modality),
        checked_units=sum(map(len, units.values())),
        checked_labels=sum(map(len, names.values())),
        positive_triples=sum(len(row["joint"]) for row in records),
        bytes=(HERE / "overlap.json").stat().st_size,
        max_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        seconds=round(time.monotonic() - started, 2),
    )
    save("build.json", audit)
    print(audit)
