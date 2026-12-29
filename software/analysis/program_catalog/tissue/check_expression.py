"""Run from program_catalog after rebuilding the expression index, using python3 tissue/check_expression.py."""

from pathlib import Path
import json, h5py, numpy as np, pandas as pd, scipy.sparse as sp

P = Path("../program_discovery/discovery/population")
A = Path("../reference_atlas/release")
S = Path("../program_families/atlas/cells")
E = Path("portal/explorer")


def vec(k):
    return np.load(P / (k + ".npy"), mmap_mode="r")


def dat(k):
    return np.load(E / (k + ".npy"), mmap_mode="r")


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False)


cats = json.load(open(P / "categories.json"))
groups = read(E / "groups.tsv")
genes = read(E / "genes.tsv").gene.to_numpy()
assert np.array_equal(read(S / "genes.tsv").gene, genes)
units = read(A / "units.tsv")
ar = np.load(A / "analysis_rows.npy", mmap_mode="r")
assert len(ar) == 23031807 and np.array_equal(ar, vec("archive_row"))
assert np.all(ar[1:] > ar[:-1])
ix = pd.Index(units.unit).get_indexer(cats["unit"])
assert ix.min() >= 0
mm = sp.load_npz(A / "measured_genes.npz").tocsr()
assert (mm != sp.load_npz(S / "measured.npz")).nnz == 0
print("reference atlas named-profile row mask matches program discovery population exactly. Profiles", len(ar))
print("reference atlas measurement matrix identical to family matching. Units and genes", mm.shape)
nunit = np.bincount(vec("unit"), minlength=len(ix))
print(
    "Profile types by source scale",
    pd.Series(nunit).groupby(units.iloc[ix].scale.reset_index(drop=True)).sum().to_dict(),
)
print("Shards, non-overlap, measurement ID and mask checks", flush=True)
si = read(S / "index.tsv")
assert (
    si.start.iloc[0] == 0
    and si.stop.iloc[-1] == len(ar)
    and np.all(si.start.values[1:] == si.stop.values[:-1])
)
for it in si.itertuples():
    with h5py.File(S / it.path) as h:
        sl = slice(it.start, it.stop)
        assert np.array_equal(h["archive_row"][:], ar[sl])
        assert np.array_equal(h["measurement_id"][:], ix[vec("unit")[sl]])
print("Passed across all", len(si), "shards.")
mean = dat("mean")
den = dat("measured")
det = dat("detected")
assert mean.shape == den.shape == det.shape == (25870, 3687)
print("Rows in genes and output groups", mean.shape)
proj = groups.index[groups.cluster == ""].values
clus = groups.index[groups.cluster != ""].values
tot = np.zeros(mm.shape[0], dtype="int64")
np.add.at(tot, ix, nunit)
den_reference = np.asarray(mm.astype("int64").T @ tot)
for keys in [proj, clus]:
    assert groups.loc[keys].profiles.sum() == len(ar)
    assert np.array_equal(den_reference, den[:, keys].sum(1))
    assert np.all(
        (det[:, keys] >= 0)
        & (det[:, keys] <= den[:, keys])
        & (den[:, keys] <= groups.loc[keys].profiles.values)
    )
    print(
        "Group count, profile total, unmeasured combinations",
        len(keys),
        groups.loc[keys].profiles.sum(),
        np.sum(den[:, keys] == 0),
        flush=True,
    )
assert np.isfinite(mean).all()
assert np.max(mean[den == 0]) == 0
print(
    "All-gene measured totals agree across both independent partitions. All detections <= measured <= profiles."
)
ab = read(A / "expression_blocks.tsv")
ab["offset"] = ab.rows.cumsum() - ab.rows
rng = np.random.default_rng(120801)
maxerr = 0
nchecks = 0
for j in np.r_[
    rng.choice(
        groups.index[(groups.cluster == "") & groups.profiles.between(13, 95)], 7, replace=False
    ),
    groups.loc[clus].nsmallest(1, "profiles").index,
]:
    q = groups.loc[j]
    if q.cluster:
        idx = np.flatnonzero(vec("cluster") == cats["cluster"].index(q.cluster))
    else:
        idx = np.flatnonzero(
            (vec("project") == cats["project"].index(q.project))
            & (vec("lineage") == cats["lineage"].index(q.lineage))
        )
    assert q.profiles == len(idx)
    row = ar[idx]
    mid = ix[vec("unit")[idx]]
    # Read the original reference atlas archive at masked rows. Neither family matching values nor precompute cache accessed.
    target = mm[mid].sum(axis=0).A1.astype("int64")
    full = np.zeros(len(genes))
    pos = np.zeros(len(genes), dtype=int)
    shards = np.searchsorted(ab.offset.to_numpy(), row, side="right") - 1
    for ii in np.unique(shards):
        r0 = ab.iloc[ii]
        with h5py.File(A / r0.file) as h:
            ptr = h["indptr"][:].astype("int64")
            ptr -= ptr[0]
            for i in np.flatnonzero(shards == ii):
                off = row[i] - r0.offset
                sl = slice(ptr[off], ptr[off + 1])
                col = h["indices"][sl]
                val = h["data"][sl].astype(float)
                assert np.all(mm[mid[i], col[val > 0]].toarray()) if (val > 0).any() else True
                np.add.at(full, col, val)
                pos[np.unique(col[val > 0])] += 1
    assert np.array_equal(target, den[:, j]) and np.array_equal(pos, det[:, j])
    pred = full / np.maximum(target, 1)
    err = max(abs(pred - mean[:, j]))
    assert np.allclose(pred, mean[:, j], atol=2e-6, rtol=2e-5)
    maxerr = max(maxerr, err)
    nchecks += len(genes)
    print(
        "Checked group",
        j,
        q.lineage or q.cluster,
        "profiles",
        len(idx),
        "genes",
        len(genes),
        "max absolute error",
        err,
        flush=True,
    )
print("Total validated gene-group means", nchecks, "max absolute error", maxerr)
print(
    "X in reference release/README.md is log1p of counts scaled to 10,000 within original source feature space before common gene mapping, with normalized inputs retained for visualization."
)
print(
    "Mean is arithmetic mean of stored cell-level log values over measured profiles, with measured zeros retained. No donor or project balancing. Detection fraction uses detected/measured. When measured = 0 suppress the stored zero and return NA."
)
print(
    "Normalization source files: reference_atlas/scripts/units.py and measure.cpp. Source log-normalized inputs are linearized using expm1 before scaling. Column mapping in limit() occurs after log1p and can add transformed values for duplicate gene symbols."
)
