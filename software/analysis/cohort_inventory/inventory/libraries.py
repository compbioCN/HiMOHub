from common import *
import io, traceback, concurrent.futures
import h5py
import numpy as np
from scipy.sparse import csr_matrix, csc_matrix, save_npz


def flat(a):
    return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in a[:]])


def assay(f):
    p = Path(manifest[f]["path"])
    s = manifest[f]["projects"]
    row = dict(
        file_id=f,
        project=s,
        name=p.name,
        status="",
        genes=0,
        barcodes=0,
        pass_barcodes=0,
        kept_umi=0,
        mt_features=0,
        origin="raw_name"
        if "raw" in p.name.lower()
        else "filtered_name"
        if "filt" in p.name.lower()
        else "unspecified",
        note="",
    )
    try:
        with h5py.File(
            io.BytesIO(gzip.open(p, "rb").read()) if p.suffix == ".gz" else p, "r", locking=False
        ) as z:
            if "matrix" in z:
                M = z["matrix"]
                F = M["features"]
                g = flat(F["name"])
                idx = flat(F["id"])
                use = (
                    flat(F["feature_type"]) == "Gene Expression"
                    if "feature_type" in F
                    else np.ones(len(g), bool)
                )
            else:
                first = next(k for k in z if k.lower() in ("grch38", "hg19", "hg38", "grch37"))
                M = z[first]
                g = flat(M["gene_names"])
                idx = flat(M["genes"])
                use = np.ones(len(g), bool)
            n, nc = map(int, M["shape"][:])
            assert n == len(g) and nc == len(M["barcodes"])
            mt = np.char.startswith(np.char.upper(g), "MT-") & use
            assert use.sum() >= 500 and np.sum(np.char.startswith(idx, "ENSG") & use) >= 500
            row.update(genes=sum(use.tolist()), barcodes=nc, mt_features=int(mt.sum()))
            if not mt.sum():
                row["note"] = "no_mito_filter"
            pp = M["indptr"][:]
            cnt = np.zeros(n, np.int64)
            passed = tot = 0
            for j in range(0, nc, 40000):
                sub = pp[j : j + 40001]
                a = slice(int(sub[0]), int(sub[-1]))
                x = M["data"][a]
                i = M["indices"][a]
                assert np.all((x >= 0) & (x == x.astype(np.int64)))
                mat = csc_matrix((x, i, sub - sub[0]), shape=(n, len(sub) - 1))
                mat.sum_duplicates()
                mat.eliminate_zeros()
                if not use.all():
                    mat.data[~use[mat.indices]] = 0
                    mat.eliminate_zeros()
                sums = mat.sum(axis=0).A1
                keep = (sums >= 500) & (np.diff(mat.indptr) >= 200)
                if mt.any():
                    keep &= mat[mt].sum(axis=0).A1 <= sums * 0.2
                cnt += mat[:, keep].sum(axis=1).A1.astype(np.int64)
                passed += int(keep.sum())
                tot += int(sums[keep].sum())
            assert cnt.sum() == tot
            row.update(status="ok", pass_barcodes=passed, kept_umi=tot)
            names = Counter(g[use])
            d = {str(g[j]): int(cnt[j]) for j in np.where(use)[0] if names[g[j]] == 1 and g[j]}
            return row, d
    except Exception as e:
        row.update(status="review", note=type(e).__name__ + ":" + str(e)[:90])
        return row, {}


def project(rows, values, prefix):
    g = sorted({k for x in values for k in x})
    index0 = {x: i for i, x in enumerate(g)}
    save(prefix + "_genes.tsv", (dict(column=i, gene=k) for i, k in enumerate(g)))
    save(prefix + "_libraries.tsv", rows)
    a = np.full((len(rows), len(g)), -1, np.int64)
    for i, x in enumerate(values):
        for k, v in x.items():
            a[i, index0[k]] = v
    np.savez_compressed(prefix + "_counts.npz", counts=a)
    print(len(g), Counter(x["status"] for x in rows), sum(x["pass_barcodes"] for x in rows))


if __name__ == "__main__":
    ids0 = sorted(
        i
        for i, x in h5.items()
        if x["format"] == "10x_h5"
        and x["species_hint"] == "human"
        and all(
            z in projects and projects[z]["status"] != "modeled"
            for z in manifest[i]["projects"].split("|")
        )
    )
    print("requested", len(ids0), flush=True)
    import multiprocessing

    rows = []
    values = []
    with concurrent.futures.ProcessPoolExecutor(
        5, mp_context=multiprocessing.get_context("fork")
    ) as p:
        for i, (r, d) in enumerate(p.map(assay, ids0)):
            rows.append(r)
            values.append(d)
            if i % 20 == 0:
                print(i, Counter(x["status"] for x in rows), r["note"], flush=True)
    project(rows, values, "h5")
