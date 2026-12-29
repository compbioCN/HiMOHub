from archives30 import *


def brain():
    p = "GEO/GSE174647"
    q = d[d.projects.eq(p) & ~d.name.str.contains("series_matrix")]
    obs = pd.read_csv(q.path.iloc[1])
    with tarfile.open(q.path.iloc[0], "r|gz") as z:
        for i in z:
            if not i.isfile():
                continue
            f = z.extractfile(i)
            if i.name.endswith(".mtx"):
                with tempfile.NamedTemporaryFile(dir=prior.M, suffix=".mtx") as t:
                    shutil.copyfileobj(f, t)
                    t.flush()
                    with threadpool_limits(limits=1):
                        X = mmread(t.name).T.tocsr()
            if i.name.endswith("barcodes.tsv"):
                b = f.read().decode().splitlines()
            if i.name.endswith("genes.tsv"):
                g = [a.split("\t")[0] for a in f.read().decode().splitlines()]
    obs = obs.set_index("spot_name").loc[b]
    assert X.shape == (len(obs), len(g))
    print("brain", X.shape, np.mean(X.sum(1).A1 == obs.nCount_spatial.to_numpy()))
    for i, (sub, ix) in enumerate(obs.groupby("id").indices.items()):
        a = obs.iloc[ix]
        assert a.group.nunique() == 1 and len(a[["x", "y"]].drop_duplicates()) == len(a)
        name = "Multiple sclerosis" if a.group.iat[0] == "MS" else "Control"
        good = (X[ix].sum(1).A1 >= 100) & (np.diff(X[ix].indptr) >= 50)
        xy = a[["x", "y"]].values.astype(float)
        from scipy.spatial import cKDTree

        if good.sum() < 20 or len(cKDTree(xy[good]).query_pairs(1.01)) < 20:
            continue
        save(
            "CTX-" + str(i + 1).zfill(3),
            p,
            "ST",
            "Brain",
            name,
            X[ix],
            g,
            xy,
            source="Spot grid",
            grid="square",
        )


def cos():
    p = "GEO/GSE283625"
    q = d[d.projects.eq(p) & ~d.name.str.contains("series_matrix")]
    obs = pd.read_csv(q.path.iloc[1], low_memory=False).set_index("Unnamed: 0")
    blocks = []
    genes = []
    with gzip.open(q.path.iloc[0], "rt") as h:
        b = h.readline().strip().split(",")[1:]
        obs = obs.loc[b]
        for line in h:
            g, s = line.split(",", 1)
            v = np.fromstring(s, sep=",", dtype=float)
            assert len(v) == len(b) and np.all(v == np.rint(v))
            genes.append(g)
            blocks.append(csr_matrix(v))
    X = sp.vstack(blocks).T.tocsr()
    print("cos", X.shape, np.mean(X.sum(1).A1 == obs.nCount_RNA.to_numpy()))
    for i, (tag, ix) in enumerate(obs.groupby("sample").indices.items()):
        a = obs.iloc[ix]
        save(
            "COL-" + str(i + 1).zfill(2),
            p,
            "CosMx",
            "Colon",
            "Ulcerative colitis",
            X[ix],
            genes,
            a[["x_FOV_px", "y_FOV_px"]].values,
            "cells",
            labels=a.paper_cell_annotations.values,
            block=a.fov,
            minimum=(1, 1),
            source="Cell centroids",
            grid="knn",
            offset=a[["x_slide_mm", "y_slide_mm"]].values,
        )


def gef():
    p = "ArrayExpress/E-MTAB-17162"
    q = d[d.projects.eq(p)]
    meta = pd.read_table(q[q.name.str.contains("sdrf")].path.iloc[0])
    for i, (_, a) in enumerate(q[q.name.str.endswith(".gef")].iterrows()):
        r = meta[meta["Derived Array Data File"] == a["name"]].iloc[0]
        assert r["Characteristics[organism]"] == "Homo sapiens"
        with h5py.File(a.path) as h:
            assert h["geneExp/bin1/expression"].attrs["resolution"][0] == 500
            e = h["geneExp/bin1/expression"][:]
            g = h["geneExp/bin1/gene"][:]
        assert np.array_equal(np.r_[0, g["count"].cumsum()[:-1]], g["offset"])
        xy, idx = np.unique(np.c_[e["x"] // 200, e["y"] // 200], axis=0, return_inverse=True)
        X = sp.csr_matrix(
            (e["count"].astype("i4"), (idx, np.arange(len(g)).repeat(g["count"]))),
            shape=(len(xy), len(g)),
        )
        name = r["Characteristics[disease]"].capitalize()
        save(
            "STEREO-" + str(i + 1),
            p,
            "Stereo-seq",
            "Colon",
            name,
            X,
            g["gene"].astype(str),
            xy.astype(float),
            source="100 µm bins",
            grid="square",
        )


def missing():
    archive(0, d[d.name.str.startswith("GSM8674659")].iloc[0], "GEO/GSE283945")


if __name__ == "__main__":
    for task in sys.argv[1:]:
        try:
            {"brain": brain, "cos": cos, "gef": gef, "missing": missing}[task]()
        except Exception:
            traceback.print_exc()
