from hlib import *
import shutil, re, h5py, numpy as np

path = Path("work/space.h5")
src = asset("GSE206391_Preprocessed_data.h5")
if not path.exists():
    shutil.copyfile(src, path)
assert path.stat().st_size == Path(src).stat().st_size
h = h5py.File(path)


def get(k):
    o = h["obs"][k][:]
    if k not in h["obs/__categories"]:
        return o
    assert o.min() >= 0
    cats = h["obs/__categories"][k][:]
    return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in cats])[o]


sample, person, site = map(get, ["sample", "patient", "biopsy_type"])
tissue = get("in_tissue") == 1
allx = {}
for a in rows(
    "select sample_id,title,characteristics_json from geo_samples where project='GEO/GSE206391'"
):
    info = dict(x.split(": ", 1) for x in json.loads(a[2]))
    s = a["title"].split("[")[-1].rstrip("]")
    assert s not in allx
    allx[s] = info
mapx = {}
dx = {"psoriasis": "06.01", "atopic dermatitis": "06.02"}
for s in sorted(set(sample)):
    if s not in allx:
        continue
    ix = sample == s
    (p,) = set(person[ix])
    (b,) = set(site[ix])
    r = allx[s]
    assert r["patient"] == p and r["tissue type"].upper() == b
    if r["disease"] in dx:
        mapx[s] = p, b, dx[r["disease"]]
approved = {
    s
    for s, (p, b, d) in mapx.items()
    if len({z[1] for z in mapx.values() if z[0] == p and z[2] == d}) == 2
}
assert len(approved) == 28
names = list(h["var/gene_name"].asstr()[:])
assert len(names) == len(set(names))
panel = [q["symbol"] for q in read(p2 / "design/frozen_panel.tsv") if q["symbol"] in names]
pick = [names.index(g) for g in panel]
x = h["layers/counts"]
import zlib

assert x.compression == "gzip" and not x.shuffle and not x.fletcher32 and x.scaleoffset is None


def block(a, b):
    n, g = x.chunks
    y = np.empty((b - a, len(pick)), dtype=x.dtype)
    gc = np.zeros(x.shape[1], dtype=np.int64)
    tc = np.zeros(b - a, dtype=np.int64)
    for i in range(a // n * n, b, n):
        left = max(i, a)
        right = min(i + n, b)
        for j in range(0, x.shape[1], g):
            mask, payload = x.id.read_direct_chunk((i, j))
            assert not mask
            raw = np.frombuffer(zlib.decompress(payload), dtype=x.dtype).reshape(n, g)
            width = min(g, x.shape[1] - j)
            tile = raw[left - i : right - i, :width]
            assert (tile >= 0).all() and (tile == np.rint(tile)).all()
            gc[j : j + width] += tile.sum(0, dtype=np.int64)
            tc[left - a : right - a] += tile.sum(1, dtype=np.int64)
            for u, idx in enumerate(pick):
                if j <= idx < j + width:
                    y[left - a : right - a, u] = tile[:, idx - j]
    assert tc.min() > 0 and gc.sum() == tc.sum()
    return y, gc, tc


row, col = get("array_row"), get("array_col")
sums = {}
nspots = collections.Counter()
nsections = collections.Counter()
mor = []
spots = []
for s in sorted(approved):
    ix = np.flatnonzero((sample == s) & tissue)
    assert np.all(np.diff(ix) == 1)
    m, gc, tc = block(int(ix[0]), int(ix[-1] + 1))
    assert np.array_equal(m[:5, 0], x[int(ix[0]) : int(ix[0]) + 5, pick[0]])
    assert (m >= 0).all() and np.array_equal(gc[pick], m.sum(0, dtype=np.int64))
    p, b, d = mapx[s]
    b = "lesion" if b == "LESIONAL" else "reference"
    k = f"{d}_{p}_{b}"
    sums[k] = sums.get(k, 0) + gc
    nspots[k] += len(ix)
    nsections[k] += 1
    # Visium neighbours in integer array coordinates, no cross-section edges.
    coord = {(int(row[q]), int(col[q])): i for i, q in enumerate(ix)}
    assert len(coord) == len(ix)
    edges = [
        (i, coord[r + a, c + b0])
        for (r, c), i in coord.items()
        for a, b0 in [(0, 2), (1, -1), (1, 1)]
        if (r + a, c + b0) in coord
    ]
    l, r = map(np.asarray, zip(*edges))
    val = np.log1p(m.astype(float) * 10000 / tc[:, None])
    detected = (val > 0).sum(0)
    v = val - val.mean(0)
    den = (v * v).sum(0)
    moran = np.divide(
        (v[l] * v[r]).sum(0) * len(ix) / len(edges),
        den,
        out=np.full(len(den), np.nan),
        where=den > 0,
    )
    for gene, n, q in zip(panel, detected, moran):
        mor.append(
            [s, p, d, b, gene, len(ix), len(edges), n, q if n >= 10 and np.isfinite(q) else ""]
        )
    for i, q in enumerate(ix):
        spots.append([s, d, b, int(row[q]), int(col[q]), int(tc[i]), *np.rint(m[i]).astype(int)])
    print(s, d, b, len(ix), len(edges), flush=True)
write(
    "spatial_moran.tsv",
    "section subject disease_id tissue_status gene spots edges detected_spots moran_i",
    mor,
)
write(
    "spatial_panel_spots.tsv.gz",
    "section disease_id tissue_status array_row array_col total_counts " + " ".join(panel),
    spots,
)
write(
    "spatial_profiles.tsv",
    "profile disease_id subject tissue_status n_spots n_sections",
    [(k, *k.split("_"), nspots[k], nsections[k]) for k in sums],
)
write("spatial_sums.tsv.gz", "gene " + " ".join(sums), zip(names, *sums.values()))
print("rows", len(spots), "genes", len(names), "panel", len(panel))
