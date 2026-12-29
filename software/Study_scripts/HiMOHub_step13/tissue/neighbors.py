from source import *
import h5py
import hashlib
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
import collections
from pairgenes import signature as ge

dirs = read(base / "HiMOHub_phase1/tables/manifest.tsv", usecols=["name", "file_id", "path"])
gn = (
    read(base / "HiMOHub_phase3_final/multi/gland_donors.tsv")
    .query('status=="case"')
    .merge(dirs, on="file_id")
)
pos = read(
    base / "HiMOHub_phase3_final/multi/gland_positions.tsv.gz",
    usecols=["donor", "row", "col", "immune_score", "zone", "umi"],
)
rows = []
maps = []


def process(src, donor, group, sec, row, col, counts, names, immune=None):
    n = len(row)
    xy = np.c_[col, row * np.sqrt(3)]
    nei = cKDTree(xy).query_pairs(2.01, output_type="ndarray")
    A = csr_matrix((np.ones(len(nei)), nei.T), shape=(n, n))
    A += A.T
    v = counts.sum(axis=1).A1
    dep = np.log(v)
    rich = np.log((counts > 0).sum(axis=1).A1)
    features = np.stack([np.ones(n), dep, rich], axis=1)
    z = pd.DataFrame(
        dict(
            src=src,
            donor=donor,
            group=group,
            sec=sec,
            x=xy[:, 0],
            y=xy[:, 1],
            umi=v,
            score=immune if immune is not None else np.nan,
        )
    )
    zmat = []
    for pf, genes in ge.items():
        ix = [i for i, g in enumerate(names) if g in genes]
        if len(ix) < 0.8 * len(genes):
            zmat.append(np.full(n, np.nan))
            continue
        y = np.log2(1 + 1e4 * counts[:, ix].toarray() / v[:, None]).mean(axis=1)
        err = y - features @ np.linalg.lstsq(features, y, rcond=None)[0]
        zmat.append(err if np.std(err) > 0 else np.full(n, np.nan))
    # Weighted centering uses the directed edges, counting each adjacency in both directions.
    d = np.asarray(A.sum(axis=1))
    x = np.column_stack(zmat)
    x -= np.sum(x * d, axis=0) / d.sum()
    x /= np.sqrt(np.sum(x * x * d, axis=0))
    corr = x.T @ (A @ x)
    j = list(ge)
    for i, k in enumerate(j):
        for l in range(i + 1, len(j)):
            rows.append([src, donor, group, sec, k, j[l], n, int(A.sum() / 2), corr[i, l]])


for f, t in gn.groupby("path"):
    with h5py.File(f) as h:
        x = h["X"]
        o = h["obs"]

        def get(k, g=o):
            e = g[k]
            if isinstance(e, h5py.Group):
                return e["categories"].asstr()[:][e["codes"][:]]
            return e[:]

        dm = np.array(
            [hashlib.sha256(("gland|" + d).encode()).hexdigest()[:16] for d in get("donor_id")]
        )
        X = csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]), shape=x.attrs["shape"])
        nm = list(get("feature_name", h["var"]))
        freq = collections.Counter(nm)
        nm = [g if freq[g] == 1 else "" for g in nm]
        for donor in t.donor:
            m = dm == donor
            order = pd.DataFrame(
                dict(row=get("array_row")[m], col=get("array_col")[m], idx=np.flatnonzero(m))
            )
            z = pos[pos.donor == donor].merge(order, on=["row", "col"], validate="one_to_one")
            assert len(z) == (pos.donor == donor).sum() and np.allclose(
                z.umi, X[z.idx].sum(axis=1).A1
            )
            process("SS", donor, "Gland", donor, z.row, z.col, X[z.idx], nm, z.immune_score)
mor = read(base / "HiMOHub_phase3/multi/spatial_moran.tsv").drop_duplicates("section")
with h5py.File(dirs[dirs.name == "GSE206391_Preprocessed_data.h5"].path.iloc[0]) as h:

    def get(k):
        o = h["obs"][k][:]
        if k not in h["obs/__categories"]:
            return o
        cats = h["obs/__categories"][k][:]
        return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in cats])[o]

    area = get("in_tissue") == 1
    secs = get("sample")
    names = h["var/gene_name"].asstr()[:]
    row, col = get("array_row"), get("array_col")
    for r in mor.itertuples():
        ix = np.flatnonzero((secs == r.section) & area)
        assert np.all(np.diff(ix) == 1)
        X = csr_matrix(h["layers/counts"][int(ix[0]) : int(ix[-1]) + 1, :])
        process(
            "AD" if r.disease_id == 6.02 else "PsO",
            r.subject,
            r.tissue_status,
            r.section,
            row[ix],
            col[ix],
            X,
            names,
        )
        print(r.section, r.subject, flush=True)
t = pd.DataFrame(rows, columns="src donor group sec f1 f2 nspot edges r".split())
save(t, "neighbor_by_section")
z = (
    t.groupby(["f1", "f2", "donor", "group"], as_index=False)
    .r.mean()
    .pivot(index=["f1", "f2", "donor"], columns="group", values="r")
    .reset_index()
)
z["skin_delta"] = z.lesion - z.reference
save(z, "neighbor_by_subject")
rows = []
for pair, w in z.groupby(["f1", "f2"]):
    for group in ["lesion", "reference", "skin_delta", "Gland"]:
        x = w[group].dropna().values
        if len(x) < 5:
            continue
        rows.append([*pair, group, *summary(x)])
u = bh(pd.DataFrame(rows, columns="f1 f2 group n r lo hi p".split()))
save(u, "edge_tests")
print(u.groupby("group").size())
print(u.query("q<0.05").groupby("group").size())
print(u.query("q<0.05").sort_values("r").iloc[[*range(5), *range(-5, 0)]].to_string(index=False))
