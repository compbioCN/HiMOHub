import ctypes

ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
import collections, hashlib, json, sys, sqlite3, csv, gzip, os, re, itertools, concurrent.futures, tarfile, zipfile
from pathlib import Path

H = Path(__file__).resolve().parent
A = Path(os.getenv("HIMO_SOURCE_REGISTRY", H.parent.parent / "source_registry"))
C = sqlite3.connect(
    (A / "source_registry.sqlite").resolve().as_uri() + "?mode=ro&immutable=1",
    uri=True,
    check_same_thread=False,
)
C.row_factory = sqlite3.Row


def q(sql, args=()):
    return [dict(r) for r in C.execute(sql, args)]


def read(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(p, data):
    data = list(data)
    p = Path(p)
    p.parent.mkdir(exist_ok=True, parents=True)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        w = csv.DictWriter(
            f, list(dict.fromkeys(k for r in data for k in r)), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(data)


P = {r["project"]: r for r in q("select * from project_qc")}
M = {
    r["file_id"]: r
    for r in q(
        "select a.name,a.file_id,a.projects,a.category,a.role,a.modality,a.expected_bytes,a.md5,a.sha256,b.disposition,b.original_path,b.flags,b.source_format from manifest a join file_index b on a.file_id=b.file_id"
    )
}
F = collections.defaultdict(list)
for r in M.values():
    for p in r["projects"].split("|"):
        F[p].append(r)


def acc(p):
    return "GEO/GSE" + p if p.isnumeric() else p


def files(p):
    return [r for r in F[acc(p)] if r["category"] != "annotation"]


def gsm(p):
    return q("select * from geo_samples where project=? order by sample_id", (acc(p),))


def one(t):
    (a,) = [r for k, r in M.items() if k.startswith(t)]
    return a


def safe(t):
    return t if isinstance(t, dict) else one(t)


def pt(t):
    return Path(safe(t)["original_path"])


def op(t, m="rt"):
    f = pt(t)
    with f.open("rb") as fl:
        g = fl.read(2) == b"\x1f\x8b"
    return (gzip.open if g else open)(f, m)


cache = Path(os.getenv("EXTCACHE", H / "work"))


def cpath(t):
    return cache / safe(t)["file_id"] / safe(t)["name"]


def stage(t):
    r = safe(t)
    f = cpath(r)
    f.parent.mkdir(exist_ok=True, parents=True)
    if f.exists():
        assert f.stat().st_size == int(r["expected_bytes"]) and (f.parent / "SHA").exists()
        return f
    h = hashlib.sha256()
    md = hashlib.md5()
    with pt(t).open("rb") as a, (f.parent / "part").open("wb") as b:
        while v := a.read(8 * 1024 * 1024):
            h.update(v)
            md.update(v)
            b.write(v)
    assert (f.parent / "part").stat().st_size == int(r["expected_bytes"])
    if r["sha256"]:
        assert r["sha256"].lower() == h.hexdigest()
    if r["md5"] and len(r["md5"]) == 32:
        assert r["md5"].lower() == md.hexdigest()
    (f.parent / "SHA").write_text(h.hexdigest())
    (f.parent / "part").replace(f)
    return f


def op(t, m="rt"):
    f = stage(t)
    with f.open("rb") as fl:
        g = fl.read(2) == b"\x1f\x8b"
    return (gzip.open if g else open)(f, m)
