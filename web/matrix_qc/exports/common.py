"""Study-local labels and the exact reference atlas analysis-row selection."""

from prepare import HERE, ROOT, BASE
from pathlib import Path
import csv, hashlib, io, os, json, sys, time
from functools import lru_cache
import numpy as np
from concurrent.futures import ProcessPoolExecutor

STUDY = ROOT / "cellular_landscape"
FILTER = np.load(ROOT / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
LABELS = HERE.parent / "annotations.tsv"
assert len(FILTER) == 23031807 and __debug__


def atomic(path, doc):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=1))
    tmp.replace(path)


def info(i):
    return json.loads((STUDY / f"perstudy/data/{i}/info.json").read_bytes())


@lru_cache(None)
def release():
    rows = list(csv.DictReader(io.StringIO(LABELS.read_text()), delimiter="\t"))
    out = {i: {} for i in range(260)}
    for v in rows:
        i = int(v["id"])
        code = v["code"]
        label = v["label"]
        assert (
            label.startswith(code + " · ")
            and code not in out[i]
            and not set("\t\n\r\x00") & set(label)
        )
        out[i][code] = label
    assert len(rows) == 5210 and all(out.values())
    return out


def previous(i):
    return [v["label"] for v in info(i)["fields"]["local"]]


def labels(i):
    old = previous(i)
    if os.environ.get("TEST_ONLY") == "1":
        return [x + " review" for x in old]
    row = release()[i]
    assert len(old) == len(row)
    return [row[x.split(" · ")[0]] for x in old]


def digest(i):
    return hashlib.sha256("\n".join(labels(i)).encode()).hexdigest()


def load(i):
    base = STUDY / f"perstudy/data/{i}"
    d = info(i)
    rows = np.load(base / "cell.npz")["row"]
    ix = np.load(STUDY / f"study/index/{i}/verified.npy")
    assert (
        len(rows) == d["n"] == len(ix)
        and ix[0] >= 0
        and ix[-1] < len(FILTER)
        and np.array_equal(rows, FILTER[ix])
        and np.all(np.diff(ix) > 0)
    )
    with np.load(base / "layout.npz") as layout:
        g = layout["local"]
    assert len(g) == len(ix) and np.bincount(g).tolist() == [v["n"] for v in d["fields"]["local"]]
    assert all(x.startswith(f"L{j + 1} · ") for j, x in enumerate(previous(i)))
    return g


def run(func, tasks, workers):
    t = time.monotonic()
    with ProcessPoolExecutor(workers) as pool:
        for k, r in enumerate(pool.map(func, tasks), 1):
            if k % 15 == 0 or k == len(tasks):
                print(func.__name__, k, len(tasks), round(time.monotonic() - t, 2), flush=True)


def selected():
    seen = np.zeros(len(FILTER), np.int8)
    for i in range(260):
        ix = np.load(STUDY / f"study/index/{i}/verified.npy")
        assert np.all(np.diff(ix) > 0) and not seen[ix].any()
        seen[ix] = 1
    assert seen.all()
    print("Complete selection", len(seen), flush=True)
