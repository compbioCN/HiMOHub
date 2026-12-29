from common import *
import h5py, zlib

cache = Path(os.environ["MM_CACHE"])
info = next(
    r
    for r in rows(root / "source_registry/tables/manifest.tsv")
    if r["name"] == "GSE206391_Preprocessed_data.h5"
)
fp = cache / "spot.h5"
if not fp.exists():
    import shutil

    shutil.copyfile(info["path"], fp)
assert fp.stat().st_size == int(info["expected_bytes"])
h = h5py.File(fp, "r", locking=False)


def get(k):
    v = h["obs"][k][:]
    return h["obs/__categories"][k].asstr()[:][v] if k in h["obs/__categories"] else v


Sx, rr, cc, tis = map(get, ["sample", "array_row", "array_col", "in_tissue"])
x = h["layers/counts"]
genes = list(h["var/gene_name"].asstr()[:])
M = [k for k in programs if sum(g in genes for g in programs[k]) >= 24]
D0 = {k: np.array([genes.index(g) for g in programs[k] if g in genes]) for k in M}
assert min(map(len, D0.values())) >= 24
# Only sections and positions retained in the preexisting paired analyses.
meta = {r["section"]: r for r in rows(A / "spatial_moran.tsv")}
st = group(rows(A / "spatial_panel_spots.tsv.gz"), "section")
grid = []
mor = []
rng = np.random.default_rng(52704)
binned = {}
for nm, z in sorted(meta.items()):
    take = np.flatnonzero((Sx == nm) & (tis == 1))
    assert len(take) == int(z["spots"]) and np.all(np.diff(take) == 1)
    s = st[nm]
    assert np.array_equal(rr[take], [int(v["array_row"]) for v in s]) and np.array_equal(
        cc[take], [int(v["array_col"]) for v in s]
    )
    N, T = x.chunks
    Y = np.empty((len(take), x.shape[1]), dtype=x.dtype)
    for a in range(take[0] // N * N, take[-1] + 1, N):
        l = max(take[0], a)
        r = min(take[-1] + 1, a + N)
        for j in range(0, x.shape[1], T):
            mask, payload = x.id.read_direct_chunk((int(a), int(j)))
            assert not mask
            width = min(T, x.shape[1] - j)
            Y[l - take[0] : r - take[0], j : j + width] = np.frombuffer(
                zlib.decompress(payload), dtype=x.dtype
            ).reshape(N, T)[l - a : r - a, :width]
    totals = Y.sum(1, dtype=float)
    assert np.array_equal(totals, [int(v["total_counts"]) for v in s])
    key = z["disease_id"] + "_" + z["subject"] + "_" + z["tissue_status"]
    binned[key] = binned.get(key, 0) + Y.sum(0, dtype=float)
    xy = {(int(rr[k]), int(cc[k])): i for i, k in enumerate(take)}
    edges = [
        (i, xy[a + da, b + db])
        for (a, b), i in xy.items()
        for da, db in [(0, 2), (1, -1), (1, 1)]
        if (a + da, b + db) in xy
    ]
    l, r = map(np.array, zip(*edges))
    assert len(l) == int(z["edges"])
    out = [
        dict(
            section=nm,
            subject=z["subject"],
            disease_id=z["disease_id"],
            tissue_status=z["tissue_status"],
            array_row=int(rr[q]),
            array_col=int(cc[q]),
            umi=int(totals[i]),
            detected=int(np.count_nonzero(Y[i])),
        )
        for i, q in enumerate(take)
    ]
    for k, idx in D0.items():
        score = np.log1p(Y[:, idx] * 1e4 / totals[:, None]).mean(1)
        X = np.c_[np.ones(len(Y)), np.log(totals), np.log(np.count_nonzero(Y, axis=1))]
        e = score - X @ (np.linalg.pinv(X) @ score)

        def I(w):
            return len(Y) * np.sum(w[l] * w[r]) / len(l) / np.sum(w * w)

        val = I(e) if e @ e > 1e-9 else 0
        # shared permutation index across programs, fixed section.
        if k == M[0]:
            perms = rng.permuted(np.tile(np.arange(len(e)), (499, 1)), axis=1)
        if e @ e > 1e-9:
            cachee = e[perms]
            stat = np.sum(cachee[:, l] * cachee[:, r], axis=1) * len(e) / len(l) / (e @ e)
            nom = (1 + np.sum(stat >= val)) / 500
        else:
            nom = 1
        mor.append(
            dict(
                program=k,
                section=nm,
                subject=z["subject"],
                disease_id=z["disease_id"],
                tissue_status=z["tissue_status"],
                spots=len(Y),
                mapped=len(idx),
                edges=len(l),
                mean=score.mean(),
                i_raw=I(score - score.mean()) if np.ptp(score) > 0 else 0,
                i_adjusted=val,
                p=nom,
            )
        )
        if k.startswith("SK") or k in ("MP_T_01", "MP_MonoMac_01", "MP_NK_01"):
            for i, g in enumerate(out):
                g[k] = round(score[i], 6)
                g[k + "_adj"] = round(e[i], 6)
    grid += out
    print(nm, len(take), flush=True)
adjust(mor)
# exact check against independent aggregation of the same sections.
old = list(rows(A / "spatial_sums.tsv.gz"))
assert [r["gene"] for r in old] == genes
for k, v in binned.items():
    assert np.array_equal(v, [float(r[k]) for r in old])
save(dest / "skin_grid.tsv.gz", grid)
write("skin_moran", mor)
print(len(meta), len(grid), len(mor))
