"""Stream only verified HiMOHub expression-profile coordinates to the local renderer."""

from pathlib import Path
import sys, base64, json, numpy as np

hub = Path(__file__).resolve().parents[2]
p = hub / "cellular_landscape"
named = np.load(hub / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
assert named.size == 23031807
sys.path.insert(0, str(hub / "single_cell"))
import groups67 as groups


def prepare(i, key):
    directory = p / f"perstudy/data/{i}"
    d = json.loads((directory / "info.json").read_text())
    n = d["n"]
    rows = np.load(directory / "cell.npz")["row"]
    ix = np.load(p / f"study/index/{i}/verified.npy")
    assert len(rows) == n and np.array_equal(rows, named[ix]) and np.all(np.diff(ix) > 0)
    labels = [v["label"] for v in d["fields"][key]]
    counts = [int(v["n"]) for v in d["fields"][key]]
    with np.load(directory / "layout.npz") as f:
        x, y, g = [f[t] for t in ("x", "y", key)]
    assert len(x) == len(y) == len(g) == n and np.isfinite(x).all() and np.isfinite(y).all()
    assert np.bincount(g).tolist() == counts and len(labels) < 255
    g = groups.mapping(i, key)[g]
    records = groups.rows(i, key)
    labels = [r["label"] for r in records]
    counts = [r["n"] for r in records]
    assert np.bincount(g).tolist() == counts and len(labels) < 255
    enc = lambda a, dt: base64.b64encode(a.astype(dt, copy=False).tobytes()).decode()
    return dict(
        id=i,
        key=key,
        legend=[r["color"] for r in records],
        project=d["project"],
        n=n,
        labels=labels,
        counts=counts,
        x=enc(x, "<f4"),
        y=enc(y, "<f4"),
        group=enc(g, "u1"),
    )


keys = sys.argv[1].split(",")
ids = list(map(int, sys.argv[2:])) if len(sys.argv) > 2 else list(range(260))
for i in ids:
    for key in keys:
        print(json.dumps(prepare(i, key), separators=(",", ":")), flush=True)
