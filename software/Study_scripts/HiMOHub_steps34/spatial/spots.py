from common import *
from scipy.io import mmread
from scipy.sparse import csc_matrix
from scipy.spatial import cKDTree
import h5py, io
import scipy.io._fast_matrix_market as fm

fm.PARALLELISM = 1
from concurrent.futures import ProcessPoolExecutor


def parse(v):
    p = v["project"]
    s = v["name"].split("_")[0]
    title, a = {g: (t, a) for g, t, a in bygsm(p)}[s]
    vv = sourceids(p, s)
    if v["name"].endswith(".h5"):
        with h5py.File(toid(v)) as f:
            h = f["matrix"]
            ids = h["barcodes"].asstr()[:]
            feat = h["features"]["id"].asstr()[:]
            sym = h["features"]["name"].asstr()[:]
            x = csc_matrix((h["data"][:], h["indices"][:], h["indptr"][:]), shape=h["shape"][:])
    else:
        with content(next(z for z in vv if "barcodes" in z["name"])) as f:
            ids = [r.decode().strip() for r in f]
        with content(next(z for z in vv if "features.tsv" in z["name"])) as f:
            t = [r.decode().strip().split("\t") for r in f]
        feat = [z[0] for z in t]
        sym = [z[1] for z in t]
        with content(v) as f:
            x = mmread(f, spmatrix=True).tocsc()
    assert x.shape == (len(feat), len(ids))
    assert x.min() >= 0
    n = x.sum(0).A1
    keep = (n >= 500) & (np.diff(x.indptr) >= 200)
    if p.endswith(("313006", "306881", "264334", "306374", "291389")):
        keep = n >= 10
    pos = next((z for z in vv if "tissue_positions" in z["name"] and ".csv" in z["name"]), None)
    adj = []
    if pos:
        data = {r[0]: r for r in csv.reader(io.TextIOWrapper(content(pos)))}
        pts = np.array([[int(i) for i in data[k][1:4]] for k in ids])
        keep &= pts[:, 0] == 1
        coord = pts[keep, 1:] * np.array([np.sqrt(3), 1])
        edges = cKDTree(coord).query_pairs(2.02, output_type="ndarray")
        if len(edges):
            for tag, genes in [
                ("myeloid", "LST1 AIF1 TYROBP FCER1G CTSS C1QA CD68"),
                ("lymphoid", "CD3D CD3E CD79A MS4A1 TRAC CD2"),
                ("matrix", "COL1A1 COL1A2 COL3A1 DCN LUM"),
                ("IFN", "ISG15 IFIT1 IFIT2 IFIT3 MX1 MX2 OAS1 STAT1"),
            ]:
                hit = np.isin(sym, genes.split())
                num = x[hit].sum(0).A1[keep]
                z = np.log1p(1e4 * num / n[keep])
                z -= z.mean()
                if np.count_nonzero(num) >= 20 and z.var() > 0:
                    adj.append(
                        [
                            p,
                            s,
                            v["file_id"],
                            tag,
                            hit.sum(),
                            len(coord),
                            len(edges),
                            np.count_nonzero(num),
                            np.mean(z[edges[:, 0]] * z[edges[:, 1]]) / z.var(),
                        ]
                    )
    b = a.get("batch", "")
    u = a.get("study subject_id", s)
    g = a.get("phenotype", a.get("disease state", "unlinked"))
    return (
        [p, s, v["file_id"], hashunit(p, u), g, b, len(feat), len(ids), keep.sum(), n[keep].sum()],
        adj,
        feat if p.endswith(("318039", "252545")) else [],
        [p, v["file_id"], u, g, "All", keep.sum(), b],
        x[:, keep].sum(1).A1,
    )


vv = [
    v
    for p in files
    if p.split("/")[-1][3:]
    in "228972 232734 249729 252545 264334 277348 277435 285226 291389 306374 310110 313006 318039 302569 306881".split()
    for v in files[p]
    if (v["name"].endswith(".mtx.gz") and not p.endswith("318039"))
    or v["name"].endswith("matrix.h5")
]
qa = []
desc = []
groups = collections.defaultdict(list)
with ProcessPoolExecutor(3) as ex:
    jobs = [ex.submit(parse, v) for v in vv]
    for v, j in zip(vv, jobs):
        try:
            r, a, k, m, y = j.result()
        except Exception as e:
            print(v["name"], type(e), str(e)[:100], flush=True)
            continue
        qa.append(r)
        desc.extend(a)
        if len(k):
            groups[r[0][4:]].append((k, m, y))
write("spots_qc.tsv", "project gsm file_id unit group batch genes positions retained counts", qa)
write("moran.tsv", "project gsm file_id signature genes spots edges nonzero moran_I", desc)
print(len(vv), len(qa), len(desc))
for key, seq in groups.items():
    gn = seq[0][0]
    assert all(np.array_equal(k, gn) for k, m, y in seq)
    blocks(key, gn, [m for k, m, y in seq], [y for k, m, y in seq])
