from common import *
import io
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from scipy.sparse import csr_matrix

fov_rows = []
details = []


def parse(p):
    annotation = {a: (b, c) for a, b, c in bygsm(p)}
    skin = (
        {
            c["fields of view (fov)"]: (c.get("patient id", a), c["lesional/nonlesional"])
            for a, b, c in bygsm(p)
        }
        if p.endswith("314158")
        else {}
    )
    if skin:
        assert len(skin) == len(annotation)
    sec = collections.defaultdict(list)
    for v in sourceids(p, "metadata"):
        with content(v) as raw:
            reader = csv.reader(io.TextIOWrapper(raw, encoding="utf-8-sig"))
            head = next(reader)
            idx = head.index
            partner = "CD68" if "Mean.CD68" in head else "CD3"
            x, y = (
                ("x_FOV_px", "y_FOV_px")
                if "x_FOV_px" in head
                else ("CenterX_local_px", "CenterY_local_px")
            )
            subs = ["Area", x, y, "Mean.CD45", "Mean." + partner, "Mean.PanCK"]
            ix = [idx(k) for k in subs]
            ff = idx("fov")
            bad = 0
            total = 0
            unassigned = 0
            for z in reader:
                total += 1
                field = z[ff]
                gsm = v["name"].split("_")[0]
                if p.endswith("283625"):
                    u = z[idx("sample")]
                    g = z[idx("jpouch_result")]
                    details.append(
                        (
                            z[0],
                            u,
                            g,
                            z[idx("paper_tissue_layers")],
                            z[idx("paper_cell_annotations")],
                            int(z[idx("nCount_RNA")]),
                        )
                    )
                elif skin:
                    if field not in skin:
                        unassigned += 1
                        continue
                    u, g = skin[field]
                    if g not in ("LS", "NL"):
                        unassigned += 1
                        continue
                else:
                    title, ann = annotation[gsm]
                    u = gsm
                    g = ann.get("lesion severity", title.split(" ")[0])
                try:
                    row = [float(z[j]) for j in ix]
                except ValueError:
                    bad += 1
                    continue
                if row[0] <= 0 or min(row[3:]) < 0 or not all(map(np.isfinite, row)):
                    bad += 1
                    continue
                sec[u, g, field, v["file_id"]].append(row)
            print(p, gsm, total, bad, unassigned, flush=True)
            meta.append([p, v["file_id"], total, bad, unassigned, total - bad - unassigned])
    for (u, g, field, fid), m in sorted(sec.items()):
        if len(m) < 50:
            continue
        a = np.array(m)
        ints = np.log2(1 + a[:, 3:])
        C, P, K = ints.T
        if min(ints.std(0)) <= 1e-8:
            continue
        ix = cKDTree(a[:, 1:3]).query(a[:, 1:3], k=7, workers=1)[1]
        # Resolve ties at identical coordinates, dropping self before truncation
        nb = np.array([I[I != i][:6] for i, I in enumerate(ix)])
        low, high = np.percentile(C, [25, 75])
        if low == high:
            continue
        fn = lambda z: z[nb][C >= high].mean() - z[nb][C <= low].mean()
        vals = [*ints.mean(0), spearmanr(C, P).statistic, spearmanr(C, K).statistic, fn(P), fn(K)]
        fov_rows.append([p, hashunit(p, u), g, fid, field, len(m), partner, *vals])
    print("fov", p, len(sec), sum(t[0] == p for t in fov_rows), flush=True)


meta = []
for k in ("234713", "277441", "283625", "314158"):
    parse("GEO/GSE" + k)
labels = "CD45 partner PanCK rho_CD45_partner rho_CD45_PanCK neighbor_partner neighbor_PanCK"
write("if_input_qc.tsv", "project file_id rows bad unlinked_or_ref retained", meta)
write("if_fov.tsv.gz", "project unit group file_id fov n marker " + labels, fov_rows)
agg = collections.defaultdict(list)
for r in fov_rows:
    agg[(*r[:4], r[6])].append(r)
out = []
for (p, u, g, fid, k), seq in sorted(agg.items()):
    z = np.array([r[7:] for r in seq])
    n = np.array([r[5] for r in seq])
    out.append([p, u, g, fid, len(n), n.sum(), k, *z.mean(0)])
write("if_specimen.tsv", "project unit group file_id fovs n marker " + labels, out)
p = "GEO/GSE283625"
(vc,) = sourceids(p, "counts.csv")
fy = content(vc)
ids = fy.readline().decode().strip().split(",")[1:]
lk = {r[0]: r[1:] for r in details}
assert len(lk) == len(details) == len(ids) == len(set(ids))
lookup = {}
a = []
b = []
expected = []
for i, id0 in enumerate(ids):
    u, g, zone, t, n = lk[id0]
    expected.append(n)
    if n < 10:
        continue
    for name in ("All", "layer_" + zone, "class_" + t):
        key = (u, g, name)
        if key not in lookup:
            lookup[key] = len(lookup)
        a.append(lookup[key])
        b.append(i)
op = csr_matrix((np.ones(len(a), np.int64), (a, b)), shape=(len(lookup), len(ids)))
ng = []
ys = []
ct = np.zeros(len(ids), np.int64)
for row in fy:
    k, s = row.split(b",", 1)
    z = np.fromstring(s, sep=",", dtype=np.int64)
    assert len(z) == len(ids) and z.min() >= 0
    ct += z
    ng.append(k.decode())
    ys.append(op @ z)
print(
    "columns match", np.mean(ct == expected), np.corrcoef(ct, expected)[0, 1], len(ng), len(set(ng))
)
assert np.array_equal(ct, expected)
blocks(
    "GSE283625",
    ng,
    [[p, vc["file_id"], u, g, name, n, ""] for (u, g, name), n in zip(lookup, op.sum(1).A1)],
    np.array(ys).T,
)
