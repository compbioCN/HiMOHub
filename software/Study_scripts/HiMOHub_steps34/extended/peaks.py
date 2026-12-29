from submit import *


def loadref(build):
    ref = read("tables/reference" + str(build) + ".tsv")
    ref = sorted(ref, key=lambda r: (r["chr"], int(r["tss"])))
    ch = np.array([r["chr"] for r in ref])
    center = np.array([int(r["tss"]) for r in ref])
    return ref, {k: (np.flatnonzero(ch == k), center[ch == k]) for k in sorted(set(ch))}


def signals(r):
    chrom = collections.defaultdict(list)
    with op(r) as f:
        for l in f:
            if not l.startswith("chr"):
                continue
            x = l.split("\t")
            a, b = int(x[1]), int(x[2])
            assert b > a >= 0
            chrom[x[0]].append((a, b))
    # Count promoter overlaps using half-open coordinates.
    ref, indices = refs[19 if "GSE112654" in r["projects"] else 38]
    hits = np.zeros(len(ref), int)
    for k, seq in chrom.items():
        if k not in indices:
            continue
        i, t = indices[k]
        start, end = np.asarray(seq).T
        hits[i] = np.searchsorted(np.sort(start), t + 1001) - np.searchsorted(
            np.sort(end), t - 1000, side="right"
        )
    assert np.all(hits >= 0) and np.sum(hits) > 0
    return hits, sum(len(v) for v in chrom.values())


if __name__ == "__main__":
    import multiprocessing as mp

    refs = {v: loadref(v) for v in [19, 38]}
    outs = []
    for p, build in [("112654", 19), ("282992", 38)]:
        meta = []
        types = []
        gs = {r["sample_id"]: r for r in gsm(p)}
        sy = [r["symbol"] for r in refs[build][0]]
        f = files(p)
        with mp.get_context("fork").Pool(3) as pool:
            counts = list(pool.map(signals, f))
        for r, (h, n) in zip(f, counts):
            sid = r["name"].split("_")[0]
            m = gs[sid]
            if build == 19:
                d = m["title"].split("_ATAC")[0]
                g = "case" if d.startswith("RA") else "control"
                cell = "FLS"
            else:
                t = m["title"].upper().split(",")[0].replace("_", "")
                d = re.split("CD[48]", t)[0]
                g = "case" if m["treatment_raw"] == "Patient" else "control"
                cell = "SF" if m["tissue_raw"] != "Blood" else re.search("CD[48]", t)[0]
            z = dict(
                sample=sid,
                donor=d,
                arm=g,
                file_id=r["file_id"],
                log_peaks=np.log(n),
                total_peaks=n,
                overlapping_promoters=sum(h > 0),
            )
            meta.append(z)
            types.append(cell)
            outs.append(dict(project=acc(p), subset=cell, **z))
        values = np.array([x > 0 for x, n in counts]) * 100
        for cell in sorted(set(types) - {"SF"}):
            ix = np.flatnonzero(np.array(types) == cell)
            meta0 = [meta[i] for i in ix]
            v = values[ix]
            ok = (
                (np.mean(v, 0) >= 10)
                & (np.mean(v, 0) <= 90)
                & (np.sum(v > 0, axis=0) >= 3)
                & (np.sum(v == 0, axis=0) >= 3)
            )
            feature = np.asarray(sy)[ok].tolist()
            submit(
                "ATAC_" + p + "_" + cell,
                p,
                "ATAC_peak",
                "01.01" if build == 19 else "01.09",
                "synovial fibroblasts" if build == 19 else "blood " + cell + " T cells",
                "RA vs OA" if build == 19 else "PsA vs healthy",
                "percentage points with ≥1 called peak",
                meta0,
                feature,
                v[:, ok],
                "log_peaks",
                sym=feature,
                note="TSS ±1 kb hg"
                + str(build)
                + ", peak calls rather than read coverage. Adjusted for total peaks, 10–90% pooled prevalence.",
            )
    save("tables/peak_libraries.tsv", outs)
