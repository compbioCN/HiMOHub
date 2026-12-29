from peaks import *
import scipy.sparse as sp, h5py
from scipy.spatial import cKDTree


def cs(m):
    n, m0 = m.attrs["shape"] if "shape" in m.attrs else m["shape"][:][::-1]
    z = sp.csr_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=(n, m0))
    z.sum_duplicates()
    z.eliminate_zeros()
    assert z.data.min() > 0 and np.all(z.data == z.data.astype("int32")) and z.has_canonical_format
    return z.astype("int32")


def collapse(peaks, X):
    ref, idx = ref38
    blocks = collections.defaultdict(list)
    for i, k in enumerate(peaks):
        chr0, a, b = re.split("[:-]", k)
        blocks[chr0].append((i, int(a), int(b)))
    rr = []
    cc = []
    for chrom, vals in blocks.items():
        if chrom not in idx:
            continue
        ids, centers = idx[chrom]
        nums, start, end = np.array(vals).T
        # Assign each peak by its midpoint to the nearest coding-gene TSS within 1 kb.
        mid = (start + end - 1) // 2
        l = np.searchsorted(centers, mid)
        lo = np.maximum(l - 1, 0)
        hi = np.minimum(l, len(ids) - 1)
        i = np.where(abs(mid - centers[lo]) <= abs(mid - centers[hi]), lo, hi)
        ok = abs(mid - centers[i]) <= 1000
        rr.extend(nums[ok])
        cc.extend(ids[i[ok]])
    W = sp.csr_matrix((np.ones(len(rr), int), (rr, cc)), shape=(len(peaks), len(ref)))
    return X @ W, np.asarray(W.sum(0)).ravel()


def syn():
    r = next(r for r in files("243917") if "peaksXcells" in r["name"])
    gs = {g["title"].split("_")[0]: g for g in gsm("243917") if "ATAC" in g["title"]}
    with h5py.File(cache / "peaksXcells.h5ad") as f:
        z = cs(f["X"])
        peaks = f["var/_index"].asstr()[:]
        ids = np.array(["S" + s.split("_")[0].split("-")[1] for s in f["obs/_index"].asstr()[:]])
        k = f["obs/ct"][:]
        assert k.min() >= 0
        cat = f["obs/__categories/ct"].asstr()[:][k]
        u = z.sum(axis=1).A1
        g = np.diff(z.indptr)
        assert set(ids) == set(gs) and len(set(peaks)) == len(peaks)
        meta = []
        XX = []
        for d, t in sorted(set(zip(ids, cat))):
            m = gs[d]
            dx = m["disease_raw"]
            hist = json.loads(m["characteristics_json"])[2].split(": ", 1)[-1]
            arm = "control" if hist.startswith("Moderate") else "case" if dx == "RA" else "OA"
            all0 = (ids == d) & (cat == t)
            ok = all0 & (u >= 500) & (g >= 200)
            v = z[ok].sum(axis=0).A1
            meta.append(
                dict(
                    sample=m["sample_id"] + "_" + t,
                    donor=d,
                    arm=arm,
                    file_id=r["file_id"],
                    cell_type=t,
                    histology=hist,
                    source_cells=all0.sum(),
                    cells=ok.sum(),
                    counts=v.sum(),
                )
            )
            XX.append(v)
        X = np.asarray(XX)
        assert X.sum() == u[(u >= 500) & (g >= 200)].sum()
        save("tables/synovium_atac.tsv", meta)
        sp.save_npz("tables/synovium_counts.npz", sp.csr_matrix(X))
        save("tables/synovium_peaks.tsv.gz", [dict(peak=k) for k in peaks])
        Y, n = collapse(peaks, X)
        for t in sorted(set(cat)):
            ix = [
                i
                for i, m in enumerate(meta)
                if m["cell_type"] == t
                and m["arm"] != "OA"
                and m["cells"] >= 30
                and m["counts"] >= 10000
            ]
            if min(sum(meta[i]["arm"] == a for i in ix) for a in ["case", "control"]) < 3:
                continue
            keep = (n > 0) & (np.sum(Y[ix] >= 5, 0) >= 3)
            feats = gen[keep].tolist()
            submit(
                "scATAC_243917_" + t,
                "243917",
                "scATAC",
                "01.01",
                "synovium " + t,
                "RA lymphocytic infiltration marked or band-like vs moderate",
                "log2 fold change in promoter counts",
                [meta[i] for i in ix],
                feats,
                Y[ix][:, keep],
                method="voom",
                sym=feats,
                note="RA only. Shared peak set mapped by midpoint to nearest GRCh38 coding TSS within 1 kb. Case arm has three donors.",
            )


def mix():
    all0 = []
    for p in ["280714", "277496"]:
        meta = []
        Y = []
        n = []
        for r in files(p):
            if not r["name"].endswith(".h5"):
                continue
            fd = "filtered_" in r["name"]
            base = r["name"].split("_", 1)[1].split("_filtered")[0].split("_raw")[0]
            ft = base
            if p == "280714":
                (mr,) = [x for x in F[acc(p)] if "_" + base + "_atac_peak_annotation" in x["name"]]
                s = next(x for x in gsm(p) if x["sample_id"] == mr["name"].split("_")[0])
                condition = s["disease_raw"]
                arm = "case" if s["title"].startswith("CD") else "control"
            else:
                s = next(
                    x
                    for x in gsm(p)
                    if x["title"].startswith(base + "_") and x["title"].endswith("atac")
                )
                condition = s["disease_raw"]
                arm = "case" if base.startswith("CD") else "control"
            with h5py.File(cpath(r), "r") as f:
                m = f["matrix"]
                flags = m["features/feature_type"][:] == b"Peaks"
                assert flags.sum() > 1000
                pe = m["features/id"].asstr()[:][flags]
                assert all("GRCh38" in str(a) for a in set(m["features/genome"][:][flags]))
                if not fd:
                    all0.append(
                        dict(
                            project=acc(p),
                            sample=s["sample_id"],
                            donor=base,
                            arm=arm,
                            condition=condition,
                            file_id=r["file_id"],
                            filtered=0,
                            observed=m["shape"][1],
                            peaks=flags.sum(),
                        )
                    )
                    continue
                z = cs(m)
                a = z[:, flags]
                b = z[:, ~flags]
                u = a.sum(1).A1
                g = np.diff(a.indptr)
                ok = (u >= 500) & (g >= 200) & (b.sum(1).A1 >= 500) & (np.diff(b.indptr) >= 200)
                v = a[ok].sum(0).A1
                pp, ct = collapse(pe, v[None, :])
                Y.append(pp[0])
                n.append(ct)
                info = dict(
                    sample=s["sample_id"],
                    donor=base,
                    arm=arm,
                    condition=condition,
                    file_id=r["file_id"],
                    filtered=1,
                    observed=len(ok),
                    peaks=len(pe),
                    kept=int(ok.sum()),
                    counts=v.sum(),
                )
                meta.append(info)
                all0.append(dict(project=acc(p), **info))
                print(p, base, ok.sum(), condition, flush=True)
        y = np.array(Y)
        nn = np.array(n)
        np.savez_compressed(
            "tables/atac_" + p + ".npz",
            counts=y,
            npeaks=nn,
            symbol=gen,
            donor=np.asarray([r["donor"] for r in meta]),
        )
        if p == "280714":
            keep = (np.ptp(nn, axis=0) == 0) & (nn[0] == 1) & ((y >= 5).sum(0) >= 3)
            feats = gen[keep].tolist()
            submit(
                "scATAC_280714_CD4",
                p,
                "scATAC",
                "02.01",
                "gut CD4 T cells",
                "Crohn disease vs colorectal cancer comparator",
                "log2 fold change in promoter counts",
                meta,
                feats,
                y[:, keep],
                method="voom",
                sym=feats,
                note="Exploratory, cancer comparators, one called peak per donor near TSS. Exact peak boundaries differ across samples.",
            )
    save("tables/multiome_atac.tsv", all0)


ref38 = loadref(38)
gen = np.array([r["symbol"] for r in ref38[0]])
if __name__ == "__main__":
    syn()
    mix()
