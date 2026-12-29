"""Apply the canonical name index to reference atlas project rows. Refit cluster-versus-rest tests."""

import csv, sys, json, os, time, importlib.util, collections
from multiprocessing import get_context
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
import groups67 as g

ROOT = BASE.parents[1]
OLD = ROOT / "cellular_landscape/perstudy"
DATA = BASE / "data"
STATS = BASE / "stats"
LEVELS = ("lineage", "subtype", "local")
genes = (OLD / "genes.txt").read_text().splitlines()
rows8 = np.load(ROOT / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
assert len(rows8) == 23031807
units = collections.defaultdict(list)
with (OLD / "units.tsv").open() as f:
    for u, r in enumerate(csv.DictReader(f, delimiter="\t")):
        if int(r["keep"]):
            units[int(r["id"])].append((u, int(r["local"]), int(r["a"]), int(r["b"])))
cover = np.load(OLD / "cover.npy", mmap_mode="r")


def save(path, ob):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(ob, allow_nan=False, ensure_ascii=False))
    tmp.replace(path)


def link(p, o):
    assert p.exists()
    if o.is_symlink() and o.resolve() == p.resolve():
        return
    tmp = o.with_suffix(o.suffix + ".pending")
    tmp.symlink_to(os.path.relpath(p, tmp.parent))
    tmp.replace(o)


def pool(src, dst, level, group, counts):
    name = level + "_agg.npz"
    if np.array_equal(group, np.arange(len(group))):
        link(src / name, dst / name)
        with np.load(src / name) as f:
            return f["n"], f["p"], f["s"].astype("d")
    with np.load(src / name) as f:
        shape = (len(genes), len(counts))
        triples = []
        for k, dtype in zip(("n", "p", "s"), ("i4", "i4", "d")):
            converted = np.zeros(shape, dtype)
            mat = f[k]
            assert mat.shape == (len(genes), len(group))
            for a, b in enumerate(group):
                converted[:, b] += mat[:, a]
            triples.append(converted)
    n, p, s = triples
    assert (n <= counts).all() and (n >= p).all() and (p >= 0).all()
    assert np.isfinite(s).all() and ((p > 0) == (s > 0)).all()
    # Aggregate in double precision, write the same numeric types as the source.
    tmp = dst / (name + ".part")
    with tmp.open("wb") as fp:
        np.savez(fp, n=n, p=p, s=s.astype("f"))
    tmp.replace(dst / name)
    return n, p, s


def top(labels, n, p, s, measured, detected, var):
    # Same marker summary as perstudy/fit.py, with both reference and target
    # computed from all grouped sums. No group effect or test is averaged.
    assert np.array_equal(n.sum(1), measured) and np.array_equal(p.sum(1), detected)
    vals = []
    G = s.sum(1, dtype="d")
    N = sum(r["n"] for r in labels)
    sd = np.sqrt(var + 0.02)
    for j, r in enumerate(labels):
        m = n[:, j]
        rest = measured - m
        a = s[:, j] / np.maximum(m, 1)
        b = (G - s[:, j]) / np.maximum(rest, 1)
        frac = p[:, j] / np.maximum(m, 1)
        delta = a - b
        ok = (
            (m >= 5)
            & (m >= 0.8 * r["n"])
            & (rest >= 5)
            & (rest >= 0.8 * (N - r["n"]))
            & (frac >= 0.10)
            & (delta > 0)
        )
        ix = np.flatnonzero(ok)
        score = delta[ix] * np.sqrt(frac[ix]) / sd[ix]
        for k in ix[np.argsort(-score)[:25]]:
            vals.append(
                dict(
                    label=r["label"],
                    gene=genes[k],
                    delta=round(float(delta[k]), 4),
                    mean=round(float(a[k]), 4),
                    other=round(float(b[k]), 4),
                    pct=round(100 * float(frac[k]), 2),
                    n=int(m[k]),
                )
            )
    return vals


def overlay(i):
    src = OLD / "data" / str(i)
    dst = DATA / str(i)
    dst.mkdir(exist_ok=True, parents=True)
    obj = json.loads((src / "info.json").read_bytes())
    assert obj["id"] == i
    with np.load(src / "cell.npz") as t:
        row = t["row"]
        unit = t["unit"]
        assert len(row) == obj["n"]
        for u, o, a, b in units[i]:
            assert np.array_equal(row[o : o + b - a], rows8[a:b])
            assert (unit[o : o + b - a] == u).all()
    for p in src.iterdir():
        if p.name in ("layout.npz", "markers.json", "info.json") or p.name.endswith("_agg.npz"):
            continue
        link(p, dst / p.name)
    with np.load(src / "layout.npz") as z:
        layout = dict(z)
    with np.load(src / "genes.npz") as z:
        meas, det, var = (z[k] for k in ("measured", "detect", "variance"))
    lead = {}
    for lev in LEVELS:
        m = g.mapping(i, lev)
        labels = [dict(t) for t in g.rows(i, lev)]
        assert np.array_equal(np.unique(m), np.arange(len(labels)))
        assert len(set(t["label"] for t in labels)) == len(labels)
        layout[lev] = m[layout[lev]].astype("i4")
        counts = np.bincount(layout[lev])
        assert sum(counts) == obj["n"] and np.array_equal(counts, [r["n"] for r in labels]), (
            i,
            lev,
        )
        obj["fields"][lev] = labels
        n, p, s = pool(src, dst, lev, m, counts)
        lead[lev] = top(labels, n, p, s, meas, det, var)
    tmp = dst / "layout.part"
    with tmp.open("wb") as fp:
        np.savez(fp, **layout)
    tmp.replace(dst / "layout.npz")
    obj["clusters"] = len(obj["fields"]["local"])
    save(dst / "markers.json", lead)
    save(dst / "info.json", obj)
    return i


def run_rank(i):
    return build.calc(i)


if __name__ == "__main__":
    os.umask(0o077)
    mode = sys.argv[1]
    if mode == "overlay":
        run = overlay
    elif mode == "rank":
        path = ROOT / "backend/sc30/build.py"
        spec = importlib.util.spec_from_file_location("rank30", path)
        build = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(build)
        build.H = BASE
        build.O = STATS
        STATS.mkdir(exist_ok=True)
        run = run_rank
    else:
        raise ValueError(mode)

    def size(i):
        data = ROOT / "backend/sc30/stats" / f"{i}.json"
        return json.loads(data.read_bytes())["nonzero_values"]

    studies = [30] + sorted(set(range(260)) - {30}, key=lambda i: -size(i))
    if len(sys.argv) > 3:
        studies = list(map(int, sys.argv[3:]))
    start = time.monotonic()
    made = []
    with get_context("fork").Pool(int(sys.argv[2])) as pool67:
        for x in pool67.imap_unordered(run, studies):
            made.append(x)
            print(
                len(made),
                x if mode == "overlay" else x["id"],
                round(time.monotonic() - start, 2),
                flush=True,
            )
    if mode == "rank" and len(made) == 260:
        assert (
            sum(r["cells"] for r in made) == 18770949 and sum(r["nuclei"] for r in made) == 4260858
        )
        with (BASE / "coverage.tsv").open("w") as file:
            w = csv.DictWriter(file, fieldnames=list(made[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(sorted(made, key=lambda r: r["id"]))
