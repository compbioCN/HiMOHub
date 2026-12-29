"""Refresh actual array test counts. Enrichment term eligibility mirrors compare44.ora;
the individual pathway P values are computed by that routine upon request."""

from pathlib import Path
from itertools import combinations
from collections import defaultdict
import json, time, sys, hashlib, multiprocessing as mp
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "HiMOHub_step30/portal31"))
import server31, array59, design46, contrasts, compare44

svc = server31.cached46.svc
CACHE = HERE / "audit/registry"
CACHE.mkdir(exist_ok=True)


def prepare():
    global pos, terms, libs
    pos = {}
    indices = []
    ptr = [0]
    lib = []
    for i, l in enumerate(compare44.SETS):
        for _, _, gs in compare44.gene_sets(l):
            indices.extend(pos.setdefault(g, len(pos)) for g in gs)
            ptr.append(len(indices))
            lib.append(i)
    terms = sparse.csr_matrix(
        (np.ones(len(indices), dtype="i4"), indices, ptr), shape=(len(ptr) - 1, len(pos))
    )
    libs = np.array(lib)


def eligibility(names, out, cache):
    sel = out[:, 8] < 0.05
    if not sel.any() or len(out) < 5:
        return 0, 0
    ix = out[:, 0].astype(int)
    signature = ix.tobytes()
    if signature not in cache:
        universe = set(names[i] for i in ix) - {"", "NA", "NAN", "NONE", "-"}
        present = np.zeros(len(pos), dtype="i4")
        present[[pos[g] for g in universe if g in pos]] = 1
        s = terms @ present
        ok = (s >= 5) & (s <= min(len(universe) - 1, 500))
        cache[signature] = int(len(np.unique(libs[ok]))), int(ok.sum())
    nl, nt = cache[signature]
    up = {names[i] for i in ix[sel & (out[:, 3] > out[:, 4])]} - {"", "NA", "NAN", "NONE", "-"}
    down = {names[i] for i in ix[sel & (out[:, 3] < out[:, 4])]} - {"", "NA", "NAN", "NONE", "-"}
    dirs = int(bool(up - down)) + int(bool(down - up))
    return nl if dirs else 0, nt * dirs


def compute(task):
    k, rows = task
    info = array59.ARRAYS[k]
    code = hashlib.sha256(
        json.dumps([info["fingerprint"], rows, 2], sort_keys=True).encode()
    ).hexdigest()
    dest = CACHE / (k + ".json")
    if dest.is_file():
        rec = json.loads(dest.read_text())
        if rec["code"] == code:
            return rec["rows"]
    r = svc.INDEX[k]
    if info["mapped_genes"]:
        x, _, _, scale = array59.aggregate(k)
        names = [s.strip().upper() for s in array59.genes(k)[0]]
    else:
        x, _, _, scale = svc.open_matrix(k, r)
        names = []
    cache = {}
    for d in rows:
        one, two, s = array59.design(svc, k, r, d)
        design = design46.canonical(k, one, two, s["paired"])
        if d["idx"] != 900:
            assert d["design"] == design, (k, d)
        d.update(
            n1=s["n1"],
            n2=s["n2"],
            missing=s["missingDonor"],
            paired=s["paired"],
            scale=scale,
            design=design,
            unmatched=s["unmatched"],
            tested=0,
            hits=0,
            mapped=0,
            ora_libs=0,
            ora_tests=0,
        )
        try:
            out, _ = svc.differential(x, one, two, s["paired"], None)
        except ValueError as err:
            if str(err).startswith("No testable features"):
                continue
            raise
        nl, nt = eligibility(names, out, cache) if names else (0, 0)
        d.update(
            tested=len(out),
            mapped=len(out) if names else 0,
            hits=int((out[:, 8] < 0.05).sum()),
            ora_libs=nl,
            ora_tests=nt,
        )
    contrasts.write(dest, dict(code=code, rows=rows))
    return rows


if __name__ == "__main__":
    start = time.time()
    old = json.loads((ROOT / "HiMOHub_step48/portal/release/contrasts.json").read_text())
    first = next(r for r in old if r["idx"] == 900)
    k = first["key"]
    rows = [
        dict(first, field=f, a=a, b=b, id=contrasts.key_for(k, f, a, b))
        for f, labels in svc.INDEX[k]["fields"].items()
        for a, b in combinations(labels, 2)
    ]
    old = [r for r in old if r["idx"] != 900] + rows
    fixed = []
    items = defaultdict(list)
    for row in old:
        if row["assay"] == "Microarray":
            items[row["key"]].append(row)
        else:
            fixed.append(row)
    tasks = sorted(
        items.items(),
        key=lambda p: -len(p[1]) * array59.ARRAYS[p[0]]["features"] * array59.ARRAYS[p[0]]["n"],
    )
    print(
        "Array matrices with comparisons",
        len(tasks),
        "contrasts",
        sum(map(len, items.values())),
        flush=True,
    )
    prepare()
    with mp.get_context("fork").Pool(10) as pool:
        for n, res in enumerate(pool.imap_unordered(compute, tasks), 1):
            fixed.extend(res)
            if n % 100 == 0:
                print(n, "matrices", round(time.time() - start, 2), "seconds", flush=True)
    fixed.sort(key=lambda d: tuple(d[k] for k in ["idx", "key", "field", "a", "b"]))
    assert len(fixed) == len(old) == len(set(d["id"] for d in fixed))
    contrasts.write(HERE / "contrasts.json", fixed)
    print("Done", len(fixed), round(time.time() - start, 2))
