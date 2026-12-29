"""Learn secondary programs within de novo states on a fixed panel, donor by donor."""

from states import *
from learn import train as nmf, exclude
from meta import panel as consensus
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform


def estimate(f):
    lin, j = f.name.split(".")[:2]
    k, _, d, z, _ = targets[j]
    x, m, use, idx = unpack(cache / (lin + "." + j + ".sub.npz"))
    v = np.load(f)
    assert np.array_equal(idx, v["idx"])
    lab = v["state"]
    K = int(lab.max())
    ann = list(read(d / "cell_types.tsv"))
    m0 = {a["donor"]: a for a in read(d / "pseudobulk.tsv") if a["lineage"] == lin}
    ok = {r["donor"] for r in read(d / "qc.tsv") if int(r["kept"]) >= 100}
    don, inv = np.unique(np.array([a["donor"] for a in ann])[m[:, 1]], return_inverse=True)
    ids = inv * K + lab - 1
    A = sp.csr_matrix((np.ones(len(m)), (ids, np.arange(len(m)))), shape=(len(don) * K, len(m)))
    umi = A @ m[:, 2]
    count = A.sum(1).A1
    V = (A @ x).tocsr()
    feat = (np.array(panel), np.array([not exclude.match(g) for g in panel]))
    mp = []
    log = []
    rr = []
    keep = []
    for i in range(K):
        state = lin + "." + str(i + 1)
        meta = []
        seq = []
        units = {}
        for u, pt in enumerate(don):
            h = u * K + i
            if pt not in ok or count[h] < 20 or umi[h] < 10000:
                continue
            r = dict(m0[pt], cells=int(count[h]), umi=int(umi[h]))
            sid = r.get("pair") or r.get("subject") or pt
            if sid not in units or tag(j + "|" + pt) < tag(j + "|" + units[sid][0]):
                units[sid] = (pt, h, r)
        for pt, h, r in units.values():
            seq.append(h)
            meta.append(r)
            rr.append(
                dict(
                    contrast=j,
                    state=state,
                    donor=pt,
                    cells=int(count[h]),
                    umi=int(umi[h]),
                    arm=r["arm"],
                )
            )
        keep.extend(seq)
        if len(seq) < 12:
            mods, reason = [], "n_below_12"
        else:
            mods, reason = nmf(
                z, meta, list(range(len(seq))), V[seq], feat, umi[seq], j + "|" + state
            )
        id0 = dict(contrast=j, block=origin(j), state=state, lineage=lin, n=len(seq))
        log.append(dict(**id0, reason=reason, n_modules=len(mods)))
        mp.extend(dict(**id0, **v) for v in mods)
    return log, mp, rr, V[keep].astype("i4")


if __name__ == "__main__":
    files = sorted(cache.glob("*.labels.npz"))
    with ProcessPoolExecutor(8) as e:
        r = list(e.map(estimate, files))
    parts = list(zip(*r))
    local = list(itertools.chain.from_iterable(parts[1]))
    for fn, part in zip(["training.tsv", "local.tsv.gz", "profiles.tsv.gz"], parts[:3]):
        save("states/" + fn, itertools.chain.from_iterable(part))
    sp.save_npz("states/profiles.npz", sp.vstack(parts[3], format="csr"))
    result = []
    links = []
    for (s,), rs in group(local, "state").items():
        if len(rs) < 2:
            continue
        G = [set(a["genes"].split("|")[:30]) for a in rs]
        L = np.array([[30 - len(g & h) for g in G] for h in G])
        cl = fcluster(linkage(squareform(L), method="complete"), 22, criterion="distance")
        n = 0
        for k in sorted(set(cl), key=lambda k: (-sum(cl == k), k)):
            mem = [r for i, r in enumerate(rs) if cl[i] == k]
            src = set(r["block"] for r in mem)
            if len(src) < 2:
                continue
            n += 1
            name = "SM_" + s + "_%02d" % n
            top, wt, occ = consensus(mem)
            best = max((len(set(top) & set(a["top30"].split("|"))), p) for p, a in pmap.items())
            result.append(
                dict(
                    subprogram=name,
                    state=s,
                    n_blocks=len(src),
                    n_jobs=len(set(a["contrast"] for a in mem)),
                    shared=sum(occ[g] >= 2 for g in top),
                    nearest=best[1],
                    overlap=best[0],
                    top30="|".join(top),
                )
            )
            links.extend(
                dict(
                    subprogram=name,
                    component=a["component"],
                    contrast=a["contrast"],
                    block=a["block"],
                )
                for a in mem
            )
    print(len(local), len(result), flush=True)
    save("states/subprograms.tsv", result)
    save("states/submembers.tsv", links)
