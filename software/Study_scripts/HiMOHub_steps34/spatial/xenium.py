from common import *
import duckdb, h5py
from scipy.io import mmread
from scipy.sparse import csr_matrix, csc_matrix
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
import scipy.io._fast_matrix_market as fm

fm.PARALLELISM = 1
urls = {r["file_id"]: r["url"] for r in read("sources.tsv")}
anchors = {
    "T": "CD3D CD3E CD3G TRAC",
    "B": "CD79A MS4A1 CD19",
    "M": "CD14 CD68 CD163",
    "F": "COL1A1 COL1A2 DCN LUM PDGFRA",
    "E": "EPCAM KRT5 KRT14 KRT8 KRT18 KRT19",
}


def task(raw):
    p, sample, g, unit, b, parts = raw
    vs = parts["cells"]
    vc = parts["matrix"]
    if vc["name"].endswith(".h5"):
        with h5py.File(toid(vc)) as f:
            h = f["matrix"]
            a = h["features"]
            gn = a["name"].asstr()[:]
            isgene = a["feature_type"].asstr()[:] == "Gene Expression"
            ids = h["barcodes"].asstr()[:]
            X = csc_matrix((h["data"][:], h["indices"][:], h["indptr"][:]), shape=h["shape"][:])
    else:
        with content(parts["barcodes"]) as f:
            ids = np.array([r.decode().strip() for r in f])
        with content(parts["features"]) as f:
            r = [t.decode().strip().split("\t") for t in f]
        gn = np.array([z[1] for z in r])
        isgene = np.array([z[-1] == "Gene Expression" for z in r])
        with content(vc) as f:
            X = mmread(f, spmatrix=True).tocsc()
    assert X.shape == (len(gn), len(ids))
    X = X[isgene].tocsr()
    gn = gn[isgene]
    assert len(set(gn)) == len(gn)
    n = X.sum(0).A1
    if vs["name"].endswith(".gz"):
        tmp = local(vs["file_id"] + ".pq")
        with content(vs) as f:
            tmp.write_bytes(f.read())
    else:
        tmp = toid(vs)
    db = duckdb.connect(config={"threads": 1})
    r = db.execute(
        "select cell_id,x_centroid,y_centroid,transcript_counts from read_parquet(?)", [str(tmp)]
    ).fetchnumpy()
    db.close()
    if not np.array_equal(ids, r["cell_id"]):
        q = {v: i for i, v in enumerate(r["cell_id"])}
        ind = np.array([q[a] for a in ids])
        assert len(ind) == len(q) == len(set(ind))
        r = {k: a[ind] for k, a in r.items()}
    eq = n == r["transcript_counts"]
    rho = np.corrcoef(n, r["transcript_counts"])[0, 1]
    assert eq.all() or (p.endswith("347958") and rho > 0.9), rho
    coord = np.column_stack([r["x_centroid"], r["y_centroid"]])
    ok = (n >= 10) & np.isfinite(coord).all(1)
    md = [
        p,
        sample,
        g,
        hashunit(p, unit),
        b,
        vc["file_id"],
        vs["file_id"],
        len(ids),
        ok.sum(),
        len(gn),
        n[ok].sum(),
        eq.sum(),
        rho,
    ]
    keep = gn.tolist()
    counts = X[:, ok].sum(1).A1
    signatures = {}
    for k, v in anchors.items():
        hit = [a for a in v.split() if a in keep]
        if len(hit) < 2:
            continue
        signatures[k] = (X[[keep.index(a) for a in hit]] > 0).sum(0).A1 >= 2
    if not signatures:
        return md, [], [], keep, counts
    count = np.stack(list(signatures.values())).sum(0)
    act = {k: ok & z & (count == 1) for k, z in signatures.items()}
    supp = [
        [*md[:2], k, "|".join(a for a in anchors[k].split() if a in keep), sum(val)]
        for k, val in act.items()
    ]
    out = []
    for a, z in act.items():
        if z.sum() < 10:
            continue
        for k, y in act.items():
            if a == k or y.sum() < 10:
                continue
            dist = cKDTree(coord[y]).query(coord[z], workers=1)[0]
            out.append(
                [
                    p,
                    sample,
                    g,
                    md[3],
                    a,
                    k,
                    z.sum(),
                    y.sum(),
                    np.median(dist),
                    np.mean(dist <= 25),
                    np.mean(dist <= 50),
                ]
            )
    return md, supp, out, keep, counts


def inputs():
    regions = collections.defaultdict(dict)
    for p, a in files.items():
        if not (
            p == bio
            or p.split("/")[-1]
            in ("GSE310162", "GSE347958", "GSE348638", "GSE349189", "GSE335624", "GSE339323")
        ):
            continue
        for r in a:
            n = r["name"]
            k = (
                "cells"
                if "cells.parquet" in n
                else "matrix"
                if n.endswith((".h5", ".mtx.gz"))
                else "barcodes"
                if "barcodes" in n
                else "features"
                if "features.tsv" in n
                else ""
            )
            if not k:
                continue
            s = urls[r["file_id"]].split("/")[-2] if p == bio else n.split("_")[0]
            if p.endswith("349189"):
                s = re.sub(r"_(cell_feature_matrix.h5|cells.parquet.gz)$", "", n)
            assert k not in regions[p, s], (p, k, s, n)
            regions[p, s][k] = r
    for (p, s), parts in sorted(regions.items(), reverse=True):
        if p == bio:
            x = json.loads(
                toid(
                    next(
                        v
                        for v in sourceids(p, "experiment.xenium")
                        if urls[v["file_id"]].split("/")[-2] == s
                    )
                ).read_text()
            )
            yield p, s, "unlinked", s, x["run_name"], parts
        else:
            m = {x[0]: x[1:] for x in bygsm(p)}
            if s not in m:
                yield p, s, "unlinked", s, "", parts
                continue
            title, x = m[s]
            g = x.get("disease state", x.get("disease", x.get("condition", "region")))
            u = title.split(" ")[0] if p.endswith("347958") else s
            if p.endswith("310162"):
                u = (
                    re.sub(r"-(?:0?[12])$", "", title)
                    if title.count("-") >= 4 or title.startswith("FR")
                    else title
                )
            yield p, s, g, u, x.get("panel", ""), parts


if __name__ == "__main__":
    qc = []
    sigs = []
    neigh = []
    meta = collections.defaultdict(list)
    ex = collections.defaultdict(list)
    gs = {}
    with ProcessPoolExecutor(4) as pool:
        todo = list(inputs())
        jobs = [pool.submit(task, t) for t in todo]
        for taskrow, r in zip(todo, jobs):
            try:
                a, d, o, keep, y = r.result()
            except Exception as e:
                print(taskrow[:2], type(e), str(e)[:100], flush=True)
                continue
            p, s, g, u, b, parts = taskrow
            qc.append(a)
            sigs.extend(d)
            neigh.extend(o)
            if p.endswith("310162") or (p.endswith("347958") and b == "hMulti_49g"):
                key = p[4:]
                if key not in gs:
                    gs[key] = keep
                if set(gs[key]) != set(keep):
                    print("panel mismatch", p, s)
                    continue
                meta[key].append([p, a[5], u, g, "All", a[8], b])
                ex[key].append(y[[keep.index(i) for i in gs[key]]])
            if len(qc) % 25 == 0:
                print("done", len(qc), flush=True)
    write(
        "xenium_qc.tsv",
        "project region group unit batch expression_id coordinate_id cells retained genes counts exact_counts rho_counts",
        qc,
    )
    write("xenium_anchors.tsv", "project region signature retained_markers positive", sigs)
    write(
        "xenium_neighbors.tsv",
        "project region group unit center target n_center n_target median_native_distance within25 within50",
        neigh,
    )
    for k in gs:
        blocks(k, gs[k], meta[k], ex[k])
    print("results", len(todo), len(qc), len(neigh))
