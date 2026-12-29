from scan import *
import h5py, hashlib, collections
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon

base = home
dirs = pd.read_table(
    base / "HiMOHub_phase1/tables/manifest.tsv", usecols=["name", "file_id", "path"]
)
gn = (
    read(base / "HiMOHub_phase3_final/multi/gland_donors.tsv")
    .query('status=="case"')
    .merge(dirs, on="file_id")
)
pos = pd.read_table(
    base / "HiMOHub_phase3_final/multi/gland_positions.tsv.gz",
    usecols=["donor", "row", "col", "immune_score", "zone", "umi"],
)
rows = []
maps = []
allpairs = read("cell_meta.tsv").query("q < .05")
pairs = list(dict.fromkeys(sorted(tuple(sorted(a)) for a in zip(allpairs.A, allpairs.B))))
# Score pairs only if disjoint after shared member removal.
li = sorted(set([s for p in pairs for s in [p, p[::-1]]]))
extra = ["Myeloid", "Epithelial", "Fibroblast", "Endothelial", "T"]
ge = {s: unique(*s) for s in li}
for k, m in zip(
    extra,
    [
        "LST1 CSF1R TYROBP AIF1 FCER1G",
        "KRT8 KRT18 KRT19 EPCAM KRT14 KRT5",
        "DCN COL1A1 COL1A2 PDGFRA",
        "VWF PECAM1 CDH5 CLDN5",
        "TRAC CD3D CD3E CD2",
    ],
):
    ge[k] = m.split()


def process(src, donor, group, sec, row, col, counts, names, immune=None):
    n = len(row)
    xy = np.c_[col, row * np.sqrt(3)]
    nei = cKDTree(xy).query_pairs(2.01, output_type="ndarray")
    A = csr_matrix((np.ones(len(nei)), nei.T), shape=(n, n))
    A += A.T
    v = counts.sum(axis=1).A1
    dep = np.log(v)
    rich = np.log((counts > 0).sum(axis=1).A1)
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
    scores = {}
    gg = {g: i for i, g in enumerate(names) if g}
    for pf, genes0 in ge.items():
        ix = [gg[g] for g in genes0 if g in gg]
        if len(ix) < 0.8 * len(genes0):
            scores[pf] = np.full(n, np.nan)
            continue
        y = np.log2(1 + 1e4 * counts[:, ix].toarray() / v[:, None]).mean(axis=1)
        scores[pf] = y
    Y = np.column_stack([scores[k] for k in li])
    for mode in ["Basic", "Composition"]:
        features = np.stack(
            [np.ones(n), dep, rich]
            + (
                [scores[k] for k in extra if np.isfinite(scores[k]).all()]
                if mode == "Composition"
                else []
            ),
            axis=1,
        )
        X = Y - features @ np.linalg.lstsq(features, np.nan_to_num(Y), rcond=None)[0]
        d = np.asarray(A.sum(axis=1))
        X -= np.sum(X * d, axis=0) / d.sum()
        X /= np.sqrt(np.sum(X * X * d, axis=0)).clip(min=1e-9)
        corr = X.T @ (A @ X)
        for i, j in pairs:
            l = li.index((i, j))
            h = li.index((j, i))
            rc = (
                corr[l, h]
                if np.linalg.norm(X[:, l]) > 1e-5 and np.linalg.norm(X[:, h]) > 1e-5
                else np.nan
            )
            rows.append([src, donor, group, sec, i, j, mode, n, int(A.sum() / 2), rc])
        for i, j in [("PF001", "PF068"), ("PF068", "PF001")]:
            z[mode + "_" + i] = X[:, li.index((i, j))] * np.sqrt(d.sum())
    maps.append(z)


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
            "AD" if float(r.disease_id) == 6.02 else "PsO",
            r.subject,
            r.tissue_status,
            r.section,
            row[ix],
            col[ix],
            X,
            names,
        )
        print(r.section, r.subject, flush=True)
z = pd.DataFrame(rows, columns="src donor group sec A B mode nspot edges r".split())
save(pd.concat(maps), "spot_maps")
save(z, "sections")
Y = (
    z.groupby(["mode", "A", "B", "src", "donor", "group"], as_index=False)
    .r.mean()
    .pivot(index=["mode", "A", "B", "src", "donor"], columns="group", values="r")
    .reset_index()
)
Y["paired"] = Y.lesion - Y.reference
save(Y, "pair_spatial")
L = []
for (mode, A, B), u in Y.groupby(["mode", "A", "B"]):
    for k in ["lesion", "reference", "paired", "Gland"]:
        r = u[k].dropna().values
        if len(r) < 5:
            continue
        lo, hi = st.t.interval(0.95, len(r) - 1, loc=r.mean(), scale=st.sem(r))
        L.append(
            dict(
                mode=mode,
                A=A,
                B=B,
                program_A=cats.loc[A, "name"],
                program_B=cats.loc[B, "name"],
                group=k,
                donors=len(r),
                r=r.mean(),
                lo=lo,
                hi=hi,
                p=wilcoxon(r, method="exact").pvalue,
            )
        )
L = bh(pd.DataFrame(L))
print(
    L[["A", "B", "mode", "group", "donors", "r", "p", "q"]]
    .query('q<.05 or (A=="PF001" and B=="PF068")')
    .to_string(index=False)
)
save(L, "spatial_tests")
