"""Rebuild the three project analysis levels using the canonical reference selection.

Run in a fresh output directory. Preserve profile-level activity and signature vectors.
The group-vs-complement tests, graph tests and within-donor supports are rebuilt.
"""

import os, sys, time, json, traceback, multiprocessing as mp
from pathlib import Path

for t in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[t] = "1"
os.umask(0o077)
OUT = Path(__file__).resolve().parent
BASE = OUT.parent
ROOT = BASE.parent
S = BASE / "markers"
ST = ROOT / "backend"
CELL = ROOT / "cellular_landscape/cellstate"
A = OUT / "extra30/data5"
B = OUT / "extra31/data"
T = OUT / "cellstate/data"
sys.path[:0] = list(
    map(str, [BASE, ST, ROOT / "cellular_landscape", ST / "extra30", ST / "extra31", CELL])
)
import numpy as np
import groups67 as g
import compile30 as c, build_ranks as ranks, build_lr as lr
import importlib.util as iu

_spec = iu.spec_from_file_location("pair_module", ST / "extra30/pairs30.py")
p = iu.module_from_spec(_spec)
_spec.loader.exec_module(p)
from extra30 import extra_service30 as e
from perstudy import service as sc
import common as tf_common
import tf as signed


def link(src, dst):
    if dst.is_symlink():
        assert dst.resolve() == src.resolve()
    elif not dst.exists():
        dst.symlink_to(src)
    else:
        raise RuntimeError(f"Existing output {dst}")


def start():
    for x in (A, B, T):
        x.mkdir(parents=True, exist_ok=True)
    for f in (ST / "extra30/data5").iterdir():
        if f.is_file() and f.name not in (
            "summary.json",
            "pairs.json",
            "network.json",
            "sets.json",
        ):
            link(f, A / f.name)
    for f in ("network.json", "cellchat.json"):
        link(ST / "extra31/data" / f, B / f)
    sc.path = lambda i: S / "data" / str(i)
    c.D = p.D = e.D = A
    c.S = p.S = S
    c.subs = signed.subtitles = [dict(subtypes=g.rows(i, "subtype")) for i in range(260)]
    tf_common.DATA = T
    tf_common.P = S
    lr.D = ranks.D = B
    c.m, c.spans, c.tm, c.ix, c.offs = c.vocab()
    ranks.net = e.load(B / "network.json")
    ranks.mk, ranks.sig, ranks.spans = ranks.vocab()
    ranks.abs_sig = abs(ranks.sig)
    for name, orig in [
        (A / "sets.json", ST / "extra30/data5/sets.json"),
        (A / "pairs.json", ST / "extra30/data5/pairs.json"),
        (A / "network.json", ST / "extra30/data5/network.json"),
        (B / "terms.json", ST / "extra31/data/terms.json"),
    ]:
        assert name.read_bytes() == orig.read_bytes(), name
    lr.ref = e.load(B / "cellchat.json")
    lr.genes = np.array([e.GI[a] for a in lr.ref["genes"]], "i4")
    blocks = [pair[k] for pair in lr.ref["pairs"] for k in ("ligand", "receptor")]
    lr.subunits = np.array([lr.ref["genes"].index(a) for b in blocks for a in b], "i4")
    lr.ptr = np.cumsum([0] + list(map(len, blocks[:-1])))


def means(i):
    root = B / str(i)
    root.mkdir(exist_ok=True)
    full = ST / "extra31/data" / str(i)
    for f in ["activity.bin", "tf.json"]:
        link(full / f, root / f)
    for f in ["hall.json", "hall.npy"]:
        orig = ST / "extra30/data5" / str(i) / f
        if orig.exists():
            link(orig, A / str(i) / f)
    m = {}
    with np.load(full / "means.npz") as old:
        for level in c.kinds:
            # Common scaling across all profiles of each study, so aggregation by
            # group size gives the profile mean with only float32 storage rounding.
            ids = g.mapping(i, level)
            counts = np.asarray([r["n"] for r in g.original(i)[level]], dtype="i8")
            new = np.asarray([r["n"] for r in g.rows(i, level)], dtype="i8")
            assert np.array_equal(np.bincount(ids, weights=counts), new)
            summed = np.zeros((len(new), len(old[level])), "d")
            np.add.at(summed, ids, old[level].T * counts[:, None])
            m[level] = (summed / new[:, None]).T.astype("f")
            assert np.isfinite(m[level]).all()
            assert np.max(np.abs(m[level] @ new)) / new.sum() < 1.0e-5
    np.savez(root / "means.npz", **m)


def run(i):
    try:
        t = time.monotonic()
        data = sc.path(i)
        meta = e.load(data / "info.json")
        for lv in c.kinds:
            actual = meta["fields"][lv]
            assert [a["n"] for a in actual] == [a["n"] for a in g.rows(i, lv)], (i, lv)
            if lv != "subtype":
                assert [a["label"] for a in actual] == [a["label"] for a in g.rows(i, lv)], (i, lv)
        c.job(i)
        p.one(i)
        signed.build(i)
        means(i)
        for fn in (ranks.task, lr.task):
            r = fn(i)
            if r[1] == "ERROR":
                raise RuntimeError(str(r))
        for lv, level in e.study(i)["levels"].items():
            assert level["labels"] == [a["label"] for a in g.rows(i, lv)]
            assert level["n"] == [a["n"] for a in g.rows(i, lv)]
        return i, "ok", round(time.monotonic() - t, 2)
    except Exception:
        return i, "ERROR", traceback.format_exc()


if __name__ == "__main__":
    start()
    ids = (
        [int(x) for x in sys.argv[1:]]
        if len(sys.argv) > 1
        else sorted(range(260), key=lambda i: -len(g.rows(i, "subtype")))
    )
    starttime = time.monotonic()
    fail = []
    with mp.get_context("fork").Pool(min(16, len(ids))) as pool:
        for x in pool.imap_unordered(run, ids):
            print(*x, flush=True)
            if x[1] == "ERROR":
                fail.append(x[0])
                if len(fail) > 5:
                    raise RuntimeError(fail)
    print("Elapsed", round(time.monotonic() - starttime, 2), "failures", fail)
    assert not fail
