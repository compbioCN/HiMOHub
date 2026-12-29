"""Build study-level enrichment, CC interaction screens, and TF overlap. No participant information exported."""

import os

for s in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[s] = "1"
import sys, numpy as np, csv, json, ctypes as ct, time
from pathlib import Path
from multiprocessing import get_context
from scipy.special import kolmogorov
from scipy.stats import false_discovery_control, hypergeom
from scipy.sparse import csr_matrix

H = Path(__file__).resolve().parent
P = H.parents[1] / "cellular_landscape"
S = P / "perstudy"
D = H / "data5"
projects = json.loads((S / "studies.json").read_text())
assert len(projects) == 260 and sum(x["n"] for x in projects) == 23031807
genes = (S / "genes.txt").read_text().splitlines()
assert len(genes) < 32767
gi = {g.upper(): i for i, g in enumerate(genes)}
subs = json.loads((S / "subtype_index.json").read_text())["projects"]
kinds = ["lineage", "local", "subtype"]


def write(p, x):
    p.with_suffix(".tmp").write_text(json.dumps(x, allow_nan=False, separators=(",", ":")))
    os.replace(p.with_suffix(".tmp"), p)


def vocab():
    paths = {
        "Hallmark": "hall",
        "KEGG": "c2.cp.kegg_legacy",
        "KEGG MEDICUS": "c2.cp.kegg_medicus",
        "Biological process": "c5.go.bp",
        "Cellular component": "c5.go.cc",
        "Molecular function": "c5.go.mf",
        "TF targets": "c3.tft",
        "Immunologic": "c7.immunesigdb",
        "Oncogenic": "c6.all",
    }
    ii = []
    jj = []
    terms = []
    slices = {}
    for name, tag in paths.items():
        lo = len(terms)
        for ln in (H / "sources" / (tag + ".gmt")).read_text().splitlines():
            text, url, *g = ln.split("\t")
            mapped = sorted({gi[h.upper()] for h in g if h.upper() in gi})
            if len(mapped) < 15:
                continue
            ii.extend(mapped)
            jj.extend([len(terms)] * len(mapped))
            terms.append([text, url, mapped])
        slices[name] = [lo, len(terms)]
    write(D / "sets.json", dict(ranges=slices, terms=terms))
    m = csr_matrix((np.ones(len(ii), "b"), (ii, jj)), shape=(len(genes), len(terms)))
    assert m.nnz == len(ii) and m.indptr.dtype == m.indices.dtype == np.int32
    net = {}
    for r in csv.DictReader((P / "cellstate/dorothea_hs.tsv").open(), delimiter="\t"):
        if r["confidence"] in ["A", "B"] and r["target"].upper() in gi and r["target"] != r["tf"]:
            net.setdefault(r["tf"], []).append([gi[r["target"].upper()], int(r["mor"])])
    tf = [(t, pairs) for t, pairs in sorted(net.items())]
    write(D / "network.json", tf)
    tm = np.zeros((len(tf), len(genes)), "i1")
    for j, (_, pairs) in enumerate(tf):
        tm[j, [k for k, v in pairs]] = 1
    tm = csr_matrix(tm)
    lr = sorted(
        {
            (r["source_genesymbol"], r["target_genesymbol"])
            for r in csv.DictReader((H / "sources/lr.csv").open())
            if r["resource"] == "consensus"
        }
    )
    lr = [(l, r) for l, r in lr if all(g.upper() in gi for g in l.split("_") + r.split("_"))]
    write(D / "pairs.json", lr)
    sub = [[gi[g.upper()] for g in x.split("_")] for a in lr for x in a]
    index = np.array([y for x in sub for y in x])
    off = np.cumsum([0] + [len(x) for x in sub[:-1]])
    return m, slices, tm, index, off


lib = ct.CDLL(str(H / "rank30.so")).enrich
lib.restype = None
lib.argtypes = [ct.c_int] * 2 + [ct.c_void_p] * 5


def enrich(ranks):
    n = len(ranks)
    k = np.zeros(m.shape[1], "i4")
    es = np.zeros(len(k), "f4")
    lib(n, len(k), *(a.ctypes.data for a in (ranks, m.indptr, m.indices, k, es)))
    ok = (k >= 15) & (k <= 500) & (n >= 2 * k)
    out = np.full(len(k), np.nan, dtype=[("k", "f4"), ("es", "f4"), ("p", "f8"), ("q", "f8")])
    out["k"] = k
    out["es"][ok] = es[ok]
    z = np.sqrt(k[ok] * (1 - k[ok] / n))
    out["p"][ok] = kolmogorov(np.abs(es[ok]) * (z + 0.12 + 0.11 / z))
    for l, h in spans.values():
        take = ok[l:h]
        if np.any(take):
            out["q"][l:h][take] = false_discovery_control(out["p"][l:h][take])
    return out


def cci(base, s, n, p, counts, labels):
    keep = np.nonzero(counts >= 5)[0]
    # For complexes, all subunits must exceed thresholds. The minimum component gates both signals.
    cnt = n[ix][:, keep]
    det = p[ix][:, keep]
    valid = (cnt >= 0.8 * counts[keep]) & (cnt >= 5) & (10 * det >= cnt) & (det >= 2)
    M = np.minimum.reduceat(
        np.where(valid, s[ix][:, keep] / np.maximum(cnt, 1), 0), offs, axis=0
    ).astype("f")
    L = M[::2]
    R = M[1::2]
    ct = L.astype(bool).astype("f").T @ R.astype(bool).astype("f")
    cov = np.minimum.reduceat((cnt >= 0.8 * counts[keep]) & (cnt >= 5), offs, axis=0).astype("f")
    tested = cov[::2].T @ cov[1::2]
    np.savez_compressed(
        base / "cci.npz", L=L, R=R, count=ct.astype("i4"), tested=tested.astype("i4"), kept=keep
    )
    return (
        int(ct.sum()),
        int(tested.sum()),
        int(((L.max(axis=1) > 0) & (R.max(axis=1) > 0)).sum()) if len(keep) else 0,
    )


def job(i):
    stamp = time.time()
    o = D / str(i)
    o.mkdir(exist_ok=True)
    if (o / "info.json").exists():
        return "skip", i
    f = S / "data" / str(i)
    a = json.loads((f / "info.json").read_text())
    N = a["n"]
    with np.load(f / "genes.npz") as z:
        var = z["variance"]  # overall variance, never a variance estimate for patient inference
        variance = (var > 1e-8) & (z["detect"] >= max(3, N * 0.0005))
        denom = np.sqrt(var + 0.02)
    out = {}
    # Stable, gene-set independent order for ties, constant within study.
    tiebreak = np.random.default_rng(93000 + i).permutation(len(genes))
    for level in kinds:
        base = o / level
        base.mkdir(exist_ok=True)
        with np.load(f / (level + "_agg.npz")) as z:
            s = z["s"].astype("d")
            n = z["n"]
            p = z["p"]
        labels = [
            x["label"] for x in (subs[i]["subtypes"] if level == "subtype" else a["fields"][level])
        ]
        counts = np.array([x["n"] for x in a["fields"][level]])
        assert len(labels) == len(counts) == len(set(labels)) and counts.sum() == N
        hits, tested, npairs = cci(base, s, n, p, counts, labels)
        nt = n.sum(axis=1)
        st = s.sum(axis=1)
        groups = []
        ranks = []
        totals = {k: 0 for k in spans}
        collection = np.zeros((len(spans), len(labels)), int)
        tfrows = []
        for j, num in enumerate(counts):
            if min(num, N - num) < 5:
                continue
            a1 = n[:, j]
            b = nt - a1
            valid = variance & (a1 >= max(5, 0.8 * num)) & (b >= max(5, 0.8 * (N - num)))
            good = np.flatnonzero(valid)
            if len(good) < 50:
                continue
            d = (s[good, j] / a1[good] - (st[good] - s[good, j]) / b[good]) / denom[good]
            ordered = good[np.lexsort((tiebreak[good], -d))].astype("i4")
            ngh = len(ordered)
            groups.append(int(j))
            ranks.append(ordered)
            vals = enrich(ordered)
            np.save(base / f"{j}.npy", vals)
            for h, (k, (a0, b0)) in enumerate(spans.items()):
                nv = int(np.isfinite(vals["p"][a0:b0]).sum())
                totals[k] += nv
                collection[h, j] = nv
            k200 = min(200, int((d > 0).sum()), ngh // 10)
            top = np.zeros_like(valid)
            top[ordered[:k200]] = True
            full = tm @ valid.astype("i4")
            hit = tm @ top.astype("i4")
            eligible = full >= 5
            pv = np.full(len(full), np.nan)
            pv[eligible] = hypergeom.sf(hit[eligible] - 1, ngh, full[eligible], k200)
            qv = np.full_like(pv, np.nan)
            if eligible.any():
                qv[eligible] = false_discovery_control(pv[eligible])
            tfrows.append(np.column_stack([hit, full, pv, qv, np.full(len(hit), k200)]))
        rank = np.full((len(groups), len(genes)), -1, "i2")
        for kk, x in enumerate(ranks):
            rank[kk, : len(x)] = x
        np.savez_compressed(base / "rank.npz", rank=rank, tf=np.asarray(tfrows))
        out[level] = dict(
            labels=labels,
            n=counts.tolist(),
            groups=groups,
            sets=totals,
            collection=collection.tolist(),
            cci=hits,
            tested=tested,
            pairs=npairs,
            tf=int(np.isfinite(np.asarray(tfrows)[:, :, 2]).sum()) if tfrows else 0,
        )
    write(o / "info.json", dict(id=i, project=a["project"], n=N, levels=out))
    return i, round(time.time() - stamp, 2), sum(sum(x["sets"].values()) for x in out.values())


if __name__ == "__main__":
    os.umask(0o077)
    m, spans, tm, ix, offs = vocab()
    print("sets", m.shape, spans, "pairs", len(offs) // 2, "tf", tm.shape, flush=True)
    if len(sys.argv) > 1:
        for i in sys.argv[1:]:
            print(job(int(i)), flush=True)
    else:
        with get_context("fork").Pool(8) as pool:
            for result in pool.imap_unordered(job, range(260)):
                print(result, flush=True)
