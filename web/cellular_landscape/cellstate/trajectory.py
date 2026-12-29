from common import *
from routes import A
from collections import Counter
import sys, csv, multiprocessing as mp, traceback
from scipy.sparse import csr_matrix, csgraph
from threadpoolctl import threadpool_limits

threadpool_limits(1)
units = [[] for i in range(260)]
with open(P / "units.tsv") as f:
    for j, r in enumerate(csv.DictReader(f, delimiter="\t")):
        if int(r["keep"]):
            units[int(r["id"])].append((j, int(r["local"]), int(r["keep"])))
cover = np.load(P / "cover.npy", mmap_mode="r")


# Indexed reference atlas rows, aggregated and transposed separately inside each multi-omics project.
def marker_scores(i, folder, take, markers):
    out = np.zeros((len(take), len(markers)), "f")
    for j, o, k in units[i]:
        a, b = np.searchsorted(take, [o, o + k])
        if b <= a:
            continue
        rr = take[a:b] - o
        d = folder / str(j)
        ptr, row, val = (
            np.load(d / (nm + ".npy"), mmap_mode="r") for nm in ["ptr", "row", "value"]
        )
        for u, g in enumerate(markers):
            if not cover[j, g]:
                out[a:b, u] = np.nan
                continue
            sl = slice(ptr[g], ptr[g + 1])
            arr = np.zeros(k, "f")
            arr[row[sl]] = val[sl]
            out[a:b, u] = arr[rr]
    return out


def nearest(x, y, k):
    yy = (y * y).sum(1)
    for start in range(0, len(x), 512):
        v = x[start : start + 512]
        w = np.maximum(0, (v * v).sum(1)[:, None] + yy[None, :] - 2 * (v @ y.T))
        idx = np.argpartition(w, k, axis=1)[:, :k]
        yield start, idx, np.sqrt(np.take_along_axis(w, idx, axis=1))


def graph_time(pc, anchor, types, rng):
    # PCs fitted within each project, Euclidean KNN, symmetric length trimming.
    y = np.ascontiguousarray(pc[anchor], "f")
    m = len(y)
    k = min(26, max(10, int(np.sqrt(m))))
    J = []
    V = []
    for start, ids, v in nearest(y, y, k + 1):
        J.append(ids)
        V.append(v)
    j = np.vstack(J)
    dist = np.vstack(V)
    radius = dist.max(1)
    a = np.repeat(np.arange(m), k + 1)
    b = j.ravel()
    w = dist.ravel()
    use = (a != b) & (w <= 1.5 * np.maximum(np.minimum(radius[a], radius[b]), 0.0001))
    graph = csr_matrix((np.maximum(w[use], 1e-4), (a[use], b[use])), shape=(m, m))
    graph = graph.maximum(graph.T)
    component = csgraph.connected_components(graph, directed=False)[1]
    lab = types[anchor]
    info = np.bincount(component)
    valid = (np.bincount(component[lab == 1], minlength=len(info)) >= 10) & (
        np.bincount(component[lab == 2], minlength=len(info)) >= 10
    )
    if not valid.any():
        return None, "no shared component"
    cid = (info * valid).argmax()
    same = component == cid
    if same.mean() < 0.6:
        return None, "small connected component"
    g = same & (lab == 1)
    h = same & (lab == 2)
    # Root cells close to the early-state PC centroid. End-state labels never enter distance calculation.
    candidates = np.flatnonzero(g)
    sq = ((y[g] - y[g].mean(0)) ** 2).sum(1)
    root = candidates[np.argsort(sq)[: min(12, max(3, int(g.sum() * 0.03)))]]
    raw = csgraph.dijkstra(graph, indices=root, directed=False, min_only=True)
    cap = np.quantile(raw[same], 0.99)
    if cap <= 0:
        return None, "degenerate graph"
    t = np.minimum(raw / cap, 1)
    sep = np.median(t[h]) - np.median(t[g])
    if sep < 0.12:
        return None, "weak endpoint separation"
    tt = np.full(len(pc), np.nan, dtype="f")
    tt[anchor[same]] = t[same]
    remainder = np.setdiff1d(np.arange(len(pc)), anchor, assume_unique=True)
    if len(remainder):
        for start, jj, dd in nearest(pc[remainder], y, 10):
            indx = remainder[start : start + len(jj)]
            within = same[jj] & (dd <= 1.5 * radius[jj])
            enough = within.sum(1) >= 7
            wt = np.exp(-dd / np.maximum(dd.max(1)[:, None], 1e-6)) * within
            pred = (t[jj] * wt).sum(1) / np.maximum(wt.sum(1), 1e-9)
            tt[indx[enough]] = pred[enough]
    return (np.clip(tt, 0, 1), int(g.sum()), int(h.sum()), float(sep), int(same.sum())), None


def run(i):
    path = target(i)
    if (path / "trajectory.json").exists() and "--resume" in sys.argv:
        return
    folder, info = project(i)
    pc = np.load(folder / "pca.npy", mmap_mode="r")
    with np.load(folder / "layout.npz") as f:
        sub = f["subtype"]
        tissue = f["tissue"]
        modality = f["modality"]
        x = f["x"]
        y = f["y"]
    subcodes = [v["key"] for v in subtitles[i]["subtypes"]]
    scl = {k: j for j, k in enumerate(subcodes)}
    pairs = tissue.astype("i8") * 16 + modality
    rng = np.random.default_rng(2406 + i)
    paths = []
    audit = []
    for key, a in A.items():
        which = np.zeros(len(scl), "i1")
        for j, z in enumerate(["roots", "ends", "mid"]):
            for code in a[z]:
                if code in scl:
                    which[scl[code]] = j + 1
        labels = which[sub]
        present = np.where(labels > 0)[0]
        for pm in np.unique(pairs[present]):
            selected = present[pairs[present] == pm]
            types = labels[selected]
            tt = info["fields"]["tissue"][pm // 16]["label"]
            mm = info["fields"]["modality"][pm % 16]["label"]
            nr, ne = (int((types == j).sum()) for j in [1, 2])
            rec = dict(
                name=a["name"],
                route=key,
                tissue=tt,
                modality=mm,
                eligible=len(selected),
                n_root=nr,
                n_end=ne,
            )
            audit.append(rec)
            if tt.lower() in ("not reported", "unknown", "nan", "unspecified") or mm not in (
                "cell",
                "nucleus",
            ):
                rec["reason"] = "unspecified tissue or modality"
                continue
            if len(selected) < 100 or min(nr, ne) < 25:
                rec["reason"] = "insufficient endpoint profiles"
                continue
            anchor = np.arange(len(selected))
            if len(anchor) > 2400:
                extra = np.concatenate(
                    [
                        rng.choice(
                            np.where(types == j)[0], min(40, (types == j).sum()), replace=False
                        )
                        for j in [1, 2]
                    ]
                )
                anchor = np.sort(
                    np.r_[
                        extra,
                        rng.choice(np.setdiff1d(anchor, extra), 2400 - len(extra), replace=False),
                    ]
                )
            ans, why = graph_time(pc[selected], anchor, types, rng)
            if why:
                rec["reason"] = why
                continue
            pt, rootcount, endcount, sep, connected = ans
            ok = np.isfinite(pt)
            order = selected[ok]
            pseudotime = pt[ok]
            idxA = [gi[s] for s in a["early"] if s in gi]
            idxB = [gi[s] for s in a["late"] if s in gi]
            z = marker_scores(i, folder, order, idxA + idxB)
            passed = np.isfinite(z).all(0) & ((z > 0).sum(0) >= max(5, len(z) * 0.005))
            early = passed.copy()
            early[len(idxA) :] = False
            late = passed.copy()
            late[: len(idxA)] = False
            if min(sum(early), sum(late)) < 2:
                rec["reason"] = "insufficient marker coverage"
                continue
            left = z[:, early].mean(1)
            right = z[:, late].mean(1)
            delta = right - left
            if np.std(delta) <= 1e-9 or np.corrcoef(delta, pseudotime)[0, 1] < 0.1:
                rec["reason"] = "weak marker gradient"
                continue
            quint = np.argsort(pseudotime, kind="stable")
            parts = np.array_split(quint, 10)
            if (
                left[parts[0]].mean() <= left[parts[-1]].mean()
                or right[parts[-1]].mean() <= right[parts[0]].mean()
            ):
                rec["reason"] = "discordant marker direction"
                continue
            name = key + "_" + str(pm)
            rec.update(reason="available", key=name, n=len(order))
            used = np.asarray(idxA + idxB)
            descriptor = dict(
                key=name,
                name=a["name"],
                route=key,
                root=a["root"],
                end=a["end"],
                tissue=tt,
                modality=mm,
                n=len(order),
                eligible=len(selected),
                landmarks=len(anchor),
                connected=connected,
                n_root=int(np.sum(types[ok] == 1)),
                n_end=int(np.sum(types[ok] == 2)),
                difference=round(sep, 4),
                start_genes=genes[used[early]].tolist(),
                end_genes=genes[used[late]].tolist(),
                markers=genes[used[passed]].tolist(),
            )
            paths.append(descriptor)
            bins = []
            for j, g in enumerate(parts):
                bins.append(
                    dict(
                        bin=j + 1,
                        n=len(g),
                        time=round(float(pseudotime[g].mean()), 5),
                        start_score=round(float(left[g].mean()), 5),
                        end_score=round(float(right[g].mean()), 5),
                        means=np.round(z[g][:, passed].mean(0).astype("d"), 5).tolist(),
                    )
                )
            dump(bins, path / (name + ".json"))
            with open(path / (name + ".partial"), "wb") as f:
                np.savez_compressed(
                    f,
                    row=order.astype("i4"),
                    time=pseudotime,
                    labels=sub[order],
                    x=x[order],
                    y=y[order],
                    root_score=left,
                    end_score=right,
                )
            os.replace(path / (name + ".partial"), path / (name + ".npz"))
    if not audit:
        audit = [dict(name="All", reason="no relevant subtypes")]
    counts = Counter(v["reason"] for v in audit)
    dump(
        dict(
            id=i,
            paths=paths,
            audit=audit,
            reasons=[dict(reason=k, count=v) for k, v in counts.most_common() if k != "available"],
        ),
        path / "trajectory.json",
    )
    return i, len(paths), sum(t["n"] for t in paths)


if __name__ == "__main__":
    ids = [int(s) for s in sys.argv[1:] if s.isdigit()] or [83] + [
        t["id"] for t in sorted(studies, key=lambda h: -h["n"]) if t["id"] != 83
    ]
    with mp.Pool(4, maxtasksperchild=15) as pool:
        for result in pool.imap_unordered(run, ids):
            print(result, flush=True)
