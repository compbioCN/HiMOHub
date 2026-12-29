"""Check 10x-like Matrix Market triplets. Never infer missing partners across studies."""

from pathlib import Path
import gzip, csv, re, collections, hashlib
from concurrent.futures import ThreadPoolExecutor

base = Path(__file__).resolve().parents[1]
t = base / "tables"


def get(name):
    with (t / (name + ".tsv")).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


M = {r["file_id"]: r for r in get("manifest")}
P = {x["file_id"]: x for x in get("probes")}
cor = {
    r["file_id"]: base / r["relative_path"]
    for r in get("corrections")
    if r["outcome"] == "normalized"
}
D = collections.defaultdict(set)
for k, r in M.items():
    for proj in r["projects"].split("|"):
        D[proj, r["name"].lower().removesuffix(".gz")].add(k)


def op(k):
    p = cor.get(k, Path(M[k]["path"]))
    return (gzip.open if str(p).lower().endswith(".gz") else open)(p, "rb")


def dim(k):
    if P[k]["matrix_rows"]:
        return [int(P[k][x]) for x in ("matrix_rows", "matrix_cols", "matrix_entries")]
    with op(k) as f:
        assert f.readline(256).startswith(b"%%MatrixMarket")
        return [
            int(x) for x in next(ln for ln in f if ln.strip() and not ln.startswith(b"%")).split()
        ]


def marg(k):
    n = 0
    first = b""
    typ = set()
    species = set()
    try:
        with op(k) as f:
            for l in f:
                if not l.strip():
                    continue
                if not n:
                    first = l[:70]
                if n < 500 and (b"ENSMUSG" in l or b"ENSG0" in l):
                    species.add("mouse" if b"ENSMUSG" in l else "human")
                if n < 500 and b"\t" in l:
                    ss = l.strip().split(b"\t")
                    if len(ss) == 3 and len(ss[2]) < 42:
                        typ.add(ss[2].decode(errors="replace"))
                n += 1
        return (n, "|".join(sorted(species)), "|".join(sorted(typ))[:100])
    except Exception as e:
        return (-1, "", type(e).__name__)


def find(k, kind):
    r = M[k]
    s = r["name"].lower().removesuffix(".gz").removesuffix(".mtx")
    s = s.removesuffix("matrix")
    names = ["barcodes", "barcode", "cells"] if kind == "bc" else ["features", "genes", "gene"]
    hits = set()
    for proj in r["projects"].split("|"):
        for ext in [".txt", ".tsv"]:
            for nm in names:
                for name in {
                    s + nm + ext,
                    s.rstrip("._-") + "_" + nm + ext,
                    s.rstrip("._-") + "." + nm + ext,
                }:
                    hits.update(D.get((proj, name), ()))
    if len(hits) == 1:
        return next(iter(hits))
    return ""


a = [
    (k, find(k, "bc"), find(k, "ft"))
    for k, r in M.items()
    if r["name"].lower().removesuffix(".gz").endswith(".mtx")
]
keys = sorted({k for _, b, f in a for k in (b, f) if k})
print("MTX and partners", len(a), len(keys), flush=True)
with ThreadPoolExecutor(10) as pool:
    L = dict(zip(keys, pool.map(marg, keys)))
counts = collections.Counter()
with (t / "mtx_qc.tsv").open("w") as dst:
    w = csv.writer(dst, delimiter="\t", lineterminator="\n")
    w.writerow(
        "file_id barcode_file feature_file matrix_rows matrix_cols entries barcode_rows feature_rows reference_hint feature_type check_result".split()
    )
    for k, b, f in a:
        try:
            n, m, nn = dim(k)
        except Exception:
            n = m = nn = 0
        bn = L[b][0] if b else ""
        fn, spec, ty = L[f] if f else ("", "", "")
        if not n or not m or not nn:
            status = "empty_or_bad_header"
        elif not b or not f:
            status = "inspect_partner_names"
        elif (n, m) == (fn, bn):
            status = "dimensions_match"
        elif (n, m) == (bn, fn):
            status = "transposed_check"
        else:
            status = "inspect_dimensions"
        counts[status] += 1
        w.writerow([k, b, f, n, m, nn, bn, fn, spec, ty, status])
print(counts)
