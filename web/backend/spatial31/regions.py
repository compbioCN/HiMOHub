import os
from pathlib import Path
import numpy as np, scipy.sparse as sp
import json, csv, collections, sys, traceback, multiprocessing as mp

H = Path(__file__).resolve().parent
S = H / "sections"
D = H / "data"
read = lambda f: json.loads(f.read_text())


def annotate():
    t = Path(os.environ["HIMOHUB_TISCH_REFERENCE"])
    rows = collections.defaultdict(set)
    fs = list(t.glob("*/ST/*/results/CCI/cellchat_lr_spatial_status_index.json"))
    for f in fs:
        for r in read(f):
            if isinstance(r, dict) and r.get("pathway") and r.get("interaction_name"):
                rows[r["interaction_name"].upper()].add(r["pathway"])
    result = {a: next(iter(b)) for a, b in rows.items() if len(b) == 1}
    (H / "families.json").write_text(json.dumps(result, sort_keys=True))
    print("TISCH3 family labels", len(fs), len(result), flush=True)
    return result


def readmap(k, j):
    a, b = offsets[j : j + 2]
    file = D / k / "track.bin"
    n = int(b - a)
    if not n:
        return [np.array([], dtype=t) for t in ["i4", "f4", "f4", "u1"]]
    dat = np.memmap(file, mode="r", offset=int(a * 13), shape=(n * 13,), dtype="u1")
    return (
        dat[: 4 * n].view("i4"),
        dat[4 * n : 8 * n].view("f4"),
        dat[8 * n : 12 * n].view("f4"),
        dat[12 * n :],
    )


def regions(k):
    global offsets
    p = S / k
    dst = D / k
    if (dst / "manifest.json").exists():
        return
    m = read(p / "result.json")
    n = m["n"]
    g = m["genes"]
    with np.load(p / "map.npz") as z:
        xy = z["display"]
        dep = z["depth"].astype("d")
        rich = z["richness"]
        mt = z["mt"]
    w = np.load(p / "weights.npy")
    code = w.argmax(1)
    code[w.max(1) == 0] = -1
    with np.load(p / "network.npz") as z:
        names = z["names"].tolist()
        V = z["vals"]
    r = len(names)
    centroid = [
        np.median(xy[code == j], axis=0).tolist() if np.any(code == j) else None for j in range(r)
    ]
    with np.load(dst / "tracks.npz") as z:
        offsets = z["ptr"]
        pairs = z["names"]
        score = z["score"]
        pv = z["p"]
        q = z["q"]
    family = [families.get("_".join(a), "") for a in pairs]
    fs = collections.defaultdict(list)
    for j, cl in enumerate(family[: len(V)]):
        if cl:
            fs[cl].append(j)
    groups = [("All contacts", np.arange(len(V)))] + sorted(
        fs.items(), key=lambda a: -score[a[1]].sum()
    )
    R = np.zeros((len(groups), r, r, 2), "d")
    agg = []
    for j, (name, jj) in enumerate(groups):
        R[j, :, :, 0] = V[jj].sum(axis=0, dtype="d")
        R[j, :, :, 1] = (V[jj] > 0).sum(axis=0)
        agg.append(
            dict(
                name=name,
                pairs=len(jj),
                score=float(score[jj].sum()),
                hits=int((q[jj] < 0.05).sum()),
                top=int(jj[0]),
            )
        )
    np.savez_compressed(dst / "roles.npz", R=R, family=np.asarray(family))
    # Sparse family maps include all positive contacts even when no atlas label is assigned.
    ii = []
    oo = []
    ss = []
    off = [0]
    with open(dst / "family.bin", "wb") as out, (dst / "track.bin").open("rb") as x:
        for j, (_, jj) in enumerate(groups):
            sumv = np.zeros((2, n), "f")
            for a in jj:
                start, stop = offsets[a : a + 2]
                ct = int(stop - start)
                x.seek(start * 13)
                y = x.read(13 * ct)
                ip = np.frombuffer(y, dtype="i4", count=ct)
                sumv[:, ip] += np.frombuffer(y, dtype="f", count=2 * ct, offset=ct * 4).reshape(
                    2, -1
                )
            valid = np.flatnonzero((sumv > 0).any(0)).astype("i4")
            off.append(off[-1] + len(valid))
            out.write(valid.tobytes())
            out.write(sumv[:, valid].tobytes())
    np.save(dst / "familyptr.npy", np.asarray(off, "i8"))
    dom = np.load(p / "domains.npy")
    groups0, idx = np.unique(dom, return_inverse=True)
    counts = np.bincount(idx)
    nreg = len(groups0)
    A = sp.csr_matrix((np.ones(n, "f"), (idx, np.arange(n))), shape=(nreg, n))
    X = sp.csc_matrix(
        tuple(np.load(p / (key + ".npy"), mmap_mode="r") for key in ("data", "ind", "ptr")),
        shape=(n, g),
    )
    X.data = np.log1p(X.data * (1.0e4 / dep[X.indices])).astype("f")
    sm = (A @ X).toarray()
    X.data.fill(1.0)
    det = (A @ X).toarray()
    mu = sm / counts[:, None]
    bg = (sm.sum(0, dtype="d") - sm) / (n - counts[:, None])
    fg = det / counts[:, None]
    pct = (det.sum(0) - det) / (n - counts[:, None])
    sign = (mu - bg) * np.sqrt(np.maximum(fg, pct))
    nz = det.sum(0) > 0
    np.savez_compressed(
        dst / "region.npz",
        gene=np.flatnonzero(nz).astype("i4"),
        stats=np.stack([mu, bg, fg * 100, pct * 100, sign], axis=2)[:, nz].astype("f"),
    )
    regions = []
    for a, j in enumerate(groups0):
        sel = idx == a
        regions.append(
            dict(
                domain=int(j) + 1,
                n=int(sel.sum()),
                median_counts=float(np.median(dep[sel])),
                median_genes=float(np.median(rich[sel])),
                weights=w[sel].mean(axis=0, dtype="d").tolist(),
                mt=float(np.median(mt[sel])) if m["mt"] else None,
            )
        )
    u = dict(
        id=k,
        n=n,
        genes=g,
        project=m["project"],
        names=names,
        centers=centroid,
        counts=[int((code == j).sum()) for j in range(r)],
        domains=regions,
        markers=int(nz.sum() * nreg),
        families=agg,
        pairs=len(pairs),
        contacts=len(V),
        fdr=int((q < 0.05).sum()),
        mapped=int(sum(bool(x) for x in family[: len(V)])),
    )
    (dst / "manifest.json").write_text(json.dumps(u, allow_nan=False))
    print(k, len(groups), u["markers"], u["mapped"], flush=True)


def job(k):
    try:
        regions(k)
    except Exception:
        print("FAILED", k, flush=True)
        traceback.print_exc()


if __name__ == "__main__":
    families = annotate()
    ks = sorted(
        [p.name for p in D.iterdir() if (p / "tracks.npz").exists()],
        key=lambda k: -(D / k / "track.bin").stat().st_size,
    )
    with mp.get_context("fork").Pool(9) as pool:
        pool.map(job, ks, chunksize=1)
