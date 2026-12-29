"""Read upstream processed expression + spatial coordinates. Build a deidentified per-section CSC cache."""

from pathlib import Path
import sys, os, collections, io, tempfile, traceback, re, json

HERE = Path(__file__).resolve().parent
R = HERE.parents[1]
sys.path.insert(0, str(R / "regulatory_evidence/spatial"))
import extract as prior
from extract import get, position, d, h5py, pd, np, csr_matrix, mmread, threadpool_limits, gzip
import scipy.sparse as sp

ROOT = HERE / "data"
ROOT.mkdir(exist_ok=True)
RAW = R / "cellular_landscape/space25/private/grids"
K = R / "program_discovery/spatial_reg/data"
E = R / "regulatory_evidence/spatial"
F = R / "study_harmonization/multi/gland_donors.tsv"
gland_meta = pd.read_table(F).query('status=="case"').merge(d[["file_id", "path"]], on="file_id")


def save(
    key,
    project,
    platform,
    tissue,
    condition,
    X,
    genes,
    xy,
    units="spots",
    labels=None,
    block=None,
    ref=None,
    minimum=(100, 50),
    offset=None,
    source="",
    group="",
    genes_control=None,
    grid="hex",
):
    p = ROOT / key
    p.mkdir(exist_ok=True)
    if (p / "meta.json").exists():
        return
    X = X.tocsr()
    X.eliminate_zeros()
    X.sum_duplicates()
    assert np.isfinite(X.data).all() and X.data.min() >= 0 and np.allclose(X.data, np.rint(X.data))
    genes = list(map(str, genes))
    assert X.shape == (len(xy), len(genes))
    assert np.isfinite(xy).all()
    nall = X.shape[0]
    umi = X.sum(1).A1
    det = np.diff(X.indptr)
    mt = [i for i, s in enumerate(genes) if s.upper().startswith("MT-")]
    sel = (umi >= minimum[0]) & (det >= minimum[1])
    n = int(sel.sum())
    if n < 20:
        raise RuntimeError("insufficient sites")
    if ref is not None:
        old = np.load(RAW / (ref + ".npz"))
        np.testing.assert_array_equal(old["umi"], umi[sel])
        np.testing.assert_array_equal(old["det"], det[sel])
        np.testing.assert_allclose(old["col"] * 0.5, xy[sel, 0])
        np.testing.assert_allclose(old["row"] * np.sqrt(3) * 0.5, xy[sel, 1])
    mtpct = X[:, mt].sum(1).A1[sel] / umi[sel] * 100 if mt else np.zeros(n)
    z = collections.Counter(s.upper() for s in genes)
    idx = [
        i
        for i, g in enumerate(genes)
        if z[g.upper()] == 1 and g and re.fullmatch("[A-Za-z0-9_.+@/-]+", g)
    ]
    g = np.array(genes)[idx]
    X = X[sel][:, idx].tocsc()
    if labels is None:
        labels = [""] * nall
    if block is None:
        block = np.zeros(nall, int)
    if offset is None:
        offset = xy
    blk, bcode = np.unique(np.asarray(block)[sel], return_inverse=True)
    assert X.data.max() < 2**31
    for name, arr in dict(
        data=X.data.astype("i4"), ind=X.indices.astype("i4"), ptr=X.indptr.astype("i8"), genes=g
    ).items():
        np.save(p / (name + ".npy"), arr)
    np.savez(
        p / "map.npz",
        xy=xy[sel].astype(float),
        display=offset[sel].astype(float),
        depth=umi[sel].astype("i8"),
        richness=det[sel],
        mt=mtpct,
        labels=np.asarray(labels, dtype="U")[sel],
        block=bcode.astype(int),
    )
    row = dict(
        id=key,
        project=project,
        platform=platform,
        tissue=tissue,
        condition=condition,
        n=n,
        unit=units,
        input=nall,
        genes=len(g),
        omitted=len(genes) - len(g),
        blocks=len(blk),
        source=source,
        group=group,
        median_depth=float(np.median(umi[sel])),
        median_genes=float(np.median(det[sel])),
        mt=len(mt),
        minimum=list(minimum),
        grid=grid,
    )
    (p / "meta.json").write_text(json.dumps(row))
    print(key, n, len(g), flush=True)


def section(src, study, group, dx, donor, sec, row, col, X, g):
    key = (
        sec
        if sec.startswith("GSM")
        else "S"
        + study[3:]
        + "-"
        + str(
            sorted(p.stem for p in RAW.glob("*.npz") if str(np.load(p)["study"]) == study).index(
                sec
            )
            + 1
        ).zfill(2)
    )
    project = "GEO/" + study
    if study == "CELLxGENE":
        project = gland_meta.loc[int(sec[1:]), "project"]
        key = "SG-" + sec[1:].zfill(2)
    tissue = {
        "Skin I": "Skin",
        "Skin II": "Skin",
        "Synovium": "Synovium",
        "Gland": "Salivary gland",
        "Lung": "Lung",
        "Brain": "Brain",
    }[src]
    name = {
        "AD": "Atopic dermatitis",
        "LP": "Lichen planus",
        "PSO": "Psoriasis",
        "PSA": "Psoriatic arthritis",
        "SjD": "Sjögren disease",
        "RA": "Rheumatoid arthritis",
        "NH": "Healthy",
        "OA": "Osteoarthritis",
        "healthy donor": "Healthy",
    }.get(dx, dx)
    if group in ["lesion", "reference"]:
        name += " · " + ("lesional" if group == "lesion" else "nonlesional")
    save(
        key,
        project,
        "Visium",
        tissue,
        name,
        X,
        g,
        np.c_[np.asarray(col), np.asarray(row) * np.sqrt(3)] * 0.5,
        ref=sec if (RAW / (sec + ".npz")).exists() else None,
        source="Barcode lattice" if study == "GSE202011" else "Deposited array",
        group=group,
    )


prior.save = section
prior.M = HERE / "scratch"
prior.M.mkdir(exist_ok=True)


def matrix(q):
    def file(s):
        return q[q.name.str.endswith(s)].path.iloc[0]

    if q.name.str.endswith("matrix.h5").any():
        with h5py.File(file("matrix.h5")) as h:
            a = h["matrix"]
            b = a["barcodes"].asstr()[:]
            gs = a["features/name"].asstr()[:]
            X = csr_matrix(
                (a["data"][:], a["indices"][:], a["indptr"][:]), shape=tuple(a["shape"][:][::-1])
            )
            if "feature_type" in a["features"]:
                k = a["features/feature_type"].asstr()[:] == "Gene Expression"
                X = X[:, k]
                gs = gs[k]
    else:
        b = pd.read_table(file("barcodes.tsv.gz"), header=None)[0].values
        feats = pd.read_table(file("features.tsv.gz"), header=None, keep_default_na=False)
        gs = feats[1].values
        with threadpool_limits(limits=1):
            X = mmread(file("matrix.mtx.gz")).T.tocsr()
        if 2 in feats:
            k = feats[2].to_numpy() == "Gene Expression"
            X = X[:, k]
            gs = gs[k]
    return b, gs, X


def frame(path):
    if path.endswith("csv.gz"):
        return pd.read_csv(path)

    import duckdb, shutil

    with gzip.open(path) as a, tempfile.NamedTemporaryFile(dir=prior.M, suffix=".parquet") as tmp:
        shutil.copyfileobj(a, tmp)
        tmp.flush()
        con = duckdb.connect(config={"threads": 1})
        try:
            return con.execute("select * from read_parquet(?)", [tmp.name]).df()
        finally:
            con.close()


def indexed(k):
    project = "GEO/GSE" + k
    files = d[d.projects.eq(project)]
    info = get(k)
    assert info.organism_ch1.eq("Homo sapiens").all()
    for _, r in info.iterrows():
        key = r.geo_accession
        if (ROOT / key / "meta.json").exists():
            continue
        try:
            q = files[files.name.str.startswith(key + "_")]
            b, gs, X = matrix(q)
            m = q[q.name.str.contains("positions")]
            cells = q[q.name.str.endswith(("cells.csv.gz", "cells.parquet.gz"))]
            tissue = {
                "206621": "Oral mucosa",
                "228972": "Synovium",
                "232734": "Synovium",
                "249729": "Skin",
                "285226": "Muscle",
                "302569": "Ileum",
                "306374": "Ileum and colon",
                "264334": "Kidney",
                "306881": "Small intestine",
                "313006": "Lung",
                "310162": "Lung",
                "335624": "Skin",
                "339323": "Colon",
                "347958": "Synovium",
                "348638": "Synovium",
                "252545": "Duodenum",
                "277348": "Ileum",
                "310110": "Gingiva",
                "291389": "Endometrium",
                "202011": "Skin",
            }[k]
            name = next(
                (
                    r[k]
                    for k in [
                        "disease",
                        "disease state",
                        "condition",
                        "phenotype",
                        "subject status",
                    ]
                    if k in r
                ),
                "",
            )
            if k == "232734":
                name = "Rheumatoid arthritis"
            if k == "249729":
                name = "Healthy" if "Normal" in r.tissue else "Hidradenitis suppurativa"
            if k == "302569":
                name = "Crohn disease · " + (
                    "non-strictured" if "non-strictured" in r.source_name_ch1 else "strictured"
                )
            if k == "306374":
                name = "Ulcerative colitis"
            if k == "264334":
                name = "IgA nephropathy"
            if k == "339323":
                name = "Ulcerative colitis · " + (
                    "non-inflamed" if "noninf" in q.iloc[0]["name"] else "inflamed"
                )
            if k == "277348":
                name = "Crohn disease"
            if k == "291389":
                name = r.tissue
                if "cancer" in name:
                    continue
            if k == "202011":
                name = (
                    "Psoriasis" if r.title.startswith("PSO") else "Psoriatic arthritis"
                ) + " · lesional"
            if len(cells):
                v = frame(cells.path.iloc[0])
                v["cell_id"] = v.cell_id.astype(str)
                assert v.cell_id.is_unique
                xy = (
                    v.set_index("cell_id")
                    .loc[b, ["x_centroid", "y_centroid"]]
                    .to_numpy(dtype=float)
                )
                save(
                    key,
                    project,
                    "Xenium",
                    tissue,
                    name,
                    X,
                    gs,
                    xy,
                    "cells",
                    minimum=(10, 5),
                    source="Cell centroids",
                    grid="knn",
                )
            elif len(m) and "parquet" in m.path.iloc[0]:
                v = frame(m.path.iloc[0]).set_index("barcode").loc[b]
                sel = v.in_tissue.to_numpy() == 1
                xy = v.loc[sel, ["array_col", "array_row"]].to_numpy(dtype=float)
                save(
                    key,
                    project,
                    "Visium HD",
                    tissue,
                    name,
                    X[sel],
                    gs,
                    xy,
                    minimum=(10, 5),
                    source="8 µm bins",
                    grid="square",
                )
            else:
                if len(m):
                    a = position(m.path.iloc[0])
                    v = a.loc[b]
                    sel = v[1].values == 1
                    source = "Deposited array"
                else:
                    refs = [
                        position(
                            d[
                                d.projects.eq("GEO/GSE" + s) & d.name.str.contains("positions")
                            ].path.iloc[0]
                        ).sort_index()[[2, 3]]
                        for s in ("318039", "277435")
                    ]
                    assert (
                        refs[0].equals(refs[1])
                        and len(refs[0]) == 4992
                        and pd.Index(b).isin(refs[0].index).all()
                    )
                    v = refs[0].loc[b]
                    sel = np.ones(len(b), bool)
                    source = "Barcode lattice"
                if k == "302569":
                    save(
                        key,
                        project,
                        "Visium HD",
                        tissue,
                        name,
                        X[sel],
                        gs,
                        v.loc[sel, [3, 2]].to_numpy(dtype=float),
                        source="8 µm bins",
                        grid="square",
                    )
                    continue
                xy = np.c_[v[3], v[2] * np.sqrt(3)] * 0.5
                save(key, project, "Visium", tissue, name, X[sel], gs, xy[sel], source=source)
        except Exception:
            print("failed", key, flush=True)
            traceback.print_exc()


def run(key):
    if key == "skin":
        return prior.skin()
    if key == "gland":
        return prior.gland()
    if key in ["202011", "318039", "277435", "347797"]:
        prior.ten(key)
    if key not in ["318039", "277435", "347797"]:
        indexed(key)


if __name__ == "__main__":
    for k in sys.argv[1:]:
        try:
            run(k)
        except Exception:
            traceback.print_exc()
