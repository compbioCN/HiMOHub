"""Compute the region × cell-type cross-tab absent from the marginal tables."""

from cc import *
import h5py
from scipy.sparse import csr_matrix

(source,) = [
    r
    for r in read(K / "sources.tsv")
    if r["project"] == "GEO/GSE294965" and r["filename"].endswith("processed_data.h5ad")
]
fid = source["file_id"]
path = Path(
    os.getenv(
        "HIMO_KIDNEY",
        Path(os.getenv("HIMO_OBJECTS", ROOT / "HiMOHub_downstream/objects"))
        / fid[:2]
        / fid
        / source["filename"],
    )
)
assert path.stat().st_size == int(source["bytes"])
with h5py.File(path, "r") as f:
    h = f["layers/counts"]
    o = f["obs"]
    gn = f["var/_index"].asstr()[:]
    ptr = h["indptr"][:]
    N = len(ptr) - 1
    assert h.attrs["encoding-type"] == "csr_matrix" and N == 3218210

    def cat(s):
        a = o[s]
        k = a["codes"][:].astype("int32")
        assert min(k) >= 0
        return a["categories"].asstr()[:], k

    uid, unit = cat("Patient_Sample_ID")
    labels, ty = cat("celltype_l1")
    dd, dx = cat("Disease")
    bb, batch = cat("batch")
    names = [x.replace("/", "_").replace(" ", "_") for x in labels] + ["Below_0.5"]
    prob = o["celltype_l1_prob"][:]
    ng = o["n_genes"][:]
    assert np.isfinite(prob).all()
    gl = o["is_in_glom"][:]
    pg = o["is_in_periglom"][:]
    assert not (gl & pg).any()
    regions = ["Other", "Glomerular", "Periglomerular"]
    zone = gl.astype("int32") + pg.astype("int32") * 2
    units = [hashlib.sha256(("GEO/GSE294965|" + k).encode()).hexdigest()[:16] for k in uid]
    tab = {r["unit"]: r for r in read(K / "renal_units.tsv")}
    ambiguous = {
        r["unit"] for r in read(K / "renal_key_qc.tsv") if int(r["participant_labels"]) > 1
    }
    assert len(ambiguous) == 6 and len(uid) == len(tab) == 63
    for j, u in enumerate(units):
        assert set(dd[dx[unit == j]]) == {tab[u]["group"]} and set(bb[batch[unit == j]]) == {
            tab[u]["batch"]
        }
    n = len(uid) * len(names) * 3
    x = np.zeros((2, n, len(gn)), np.int64)
    nc = np.zeros((2, n), np.int64)
    pcode = np.where(prob >= 0.5, ty, len(labels))
    keys = (unit * 3 + zone) * len(names) + pcode
    for a in range(0, N, 65536):
        b = min(N, a + 65536)
        s = slice(ptr[a], ptr[b])
        v = h["data"][s]
        assert np.all(v >= 0) and np.all(v == np.rint(v))
        z = csr_matrix(
            (v.astype("int64"), h["indices"][s], ptr[a : b + 1] - ptr[a]), shape=(b - a, len(gn))
        )
        z.sum_duplicates()
        z.eliminate_zeros()
        assert np.array_equal(np.diff(z.indptr), ng[a:b])
        ok = (z.sum(1).A1 >= 10) & (ng[a:b] >= 5)
        for mode, inc in enumerate([ok, ok & (prob[a:b] >= 0.8)]):
            col = np.flatnonzero(inc)
            key = keys[a:b][inc]
            op = csr_matrix((np.ones(len(col), np.int64), (key, col)), shape=(n, b - a))
            x[mode] += (op @ z).toarray()
            nc[mode] += np.bincount(key, minlength=n)
        if a % 524288 == 0:
            print("processed", b, int(nc[0].sum()), flush=True)
y = x.reshape(2, len(units), 3, len(names), len(gn))
nn = nc.reshape(2, len(units), 3, len(names))
assert nn[0].sum() == 2885386 and np.all(nn[1] <= nn[0]) and np.all(y[1] <= y[0])
old = list(read(K / "counts_kidney.tsv.gz"))
assert [r["feature"] for r in old] == list(gn)
margins = 0
for r in read(K / "profiles_kidney.tsv"):
    i = units.index(r["unit"])
    z = r["region"]
    if z == "All":
        q = y[0, i].sum((0, 1))
    elif z in regions:
        q = y[0, i, regions.index(z)].sum(0)
    else:
        q = y[0, i, :, names.index(z[3:])].sum(0)
    assert np.array_equal(q, np.array([int(v[r["id"]]) for v in old]))
    margins += 1
for r in read(K / "renal_composition.tsv"):
    i = units.index(r["unit"])
    z = r["region"]
    arr = nn[0, i].sum(0) if z == "All" else nn[0, i, regions.index(z)]
    assert np.array_equal(arr[:-1], [int(r["CT_" + v]) for v in names[:-1]])
assert np.all(nn[0].sum((1, 2)) == [int(tab[v]["qc"]) for v in units])
rows = []
for m, i, j, k in itertools.product(range(2), range(len(units)), range(3), range(len(names))):
    if not nn[m, i, j, k]:
        continue
    u = units[i]
    rows.append(
        dict(
            profile=len(rows),
            min_prob=("0.5", "0.8")[m] if k < len(labels) else "unassigned",
            unit=u,
            group=tab[u]["group"],
            batch=tab[u]["batch"],
            ambiguous=int(u in ambiguous),
            region=regions[j],
            cell=names[k],
            cells=nn[m, i, j, k],
            transcripts=y[m, i, j, k].sum(),
        )
    )
write("renal_profiles.tsv", rows)
np.savez_compressed(
    "renal.npz",
    x=y,
    n=nn,
    gene=np.array(gn, dtype=str),
    unit=np.array(units),
    region=np.array(regions),
    cell=np.array(names),
)
savejson(
    "logs/kidney.json",
    dict(
        project=source["project"],
        file_id=fid,
        unit_count=len(uid),
        cells=N,
        qc=nn[0].sum(),
        classified50=nn[0, :, :, :-1].sum(),
        classified80=nn[1].sum(),
        features=len(gn),
        margins_verified=margins,
        all_counts_agree=True,
    ),
)
print(Path("logs/kidney.json").read_text())
