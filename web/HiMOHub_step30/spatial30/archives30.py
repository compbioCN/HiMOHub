"""Visium archives, tissue overlays, additional unambiguous array frames."""

from extract30 import *
import zipfile, tarfile, shutil, re


def facts(key, project, tissue, name, X, gs, b, pos, scale=None, img=None):
    if isinstance(pos, bytes):
        pos = io.BytesIO(pos)
    a = position(pos)
    if len(a) > 4992:
        a[[2, 3]].sort_index().to_csv(prior.M / (key + ".csv"))
    v = a.loc[b]
    sel = v[1].values == 1
    xy = np.c_[v[3], v[2] * np.sqrt(3)] * 0.5
    # Restrict to human expression, only measured positions in tissue
    genes = np.asarray(gs, dtype=str)
    assert np.sum(genes == np.char.upper(genes)) > 0.72 * len(gs)
    save(key, project, "Visium", tissue, name, X[sel], gs, xy[sel], source="Deposited array")
    if scale and img:
        mask = sel & (X.sum(1).A1 >= 100) & (np.diff(X.indptr) >= 50)
        coords = v.loc[mask, [5, 4]].values * json.loads(scale)["tissue_lowres_scalef"]
        assert len(coords) == json.loads((ROOT / key / "meta.json").read_text())["n"]
        assert img.startswith(b"\x89PNG") and len(img) < 2000000
        np.save(ROOT / key / "image_xy.npy", coords)
        (ROOT / key / "tissue.png").write_bytes(img)


def read_h5(blob):
    with h5py.File(blob) as f:
        o = f["matrix"]
        g = o["features/name"].asstr()[:]
        b = o["barcodes"].asstr()[:]
        X = csr_matrix(
            (o["data"][:], o["indices"][:], o["indptr"][:]), shape=tuple(o["shape"][:][::-1])
        )
        if "feature_type" in o["features"]:
            m = o["features/feature_type"].asstr()[:] == "Gene Expression"
            X = X[:, m]
            g = g[m]
        X.eliminate_zeros()
    return b, g, X


def archive(index, f, pr):
    if pr.startswith("GEO"):
        gsm = f["name"].split("_")[0]
        g = get(pr[7:]).set_index("geo_accession").loc[gsm]
        if pr == "GEO/GSE283945":
            name = {
                "CD": "Crohn disease",
                "HEALTHY": "Healthy",
                "NON_CD": "Non-Crohn",
                "DIVERTICULAR": "Diverticular disease",
            }[g.disease]
            if g["fistula type"] != "NONE":
                name += " · " + g["fistula type"].lower()
            tissue = "Intestine"
        elif pr == "GEO/GSE326094":
            name = "Vitiligo"
            tissue = "Skin"
        else:
            name = "Gingival tissue"
            tissue = "Gingiva"
    else:
        k = pr.split("/")[-1]
        gsm = k + "-" + str(index + 1)
        meta = pd.read_table(d[d.name.eq(k + ".sdrf.txt")].path.iloc[0])
        r = meta[meta.eq(f["name"]).any(axis=1)].iloc[0]
        assert r["Characteristics[organism]"] == "Homo sapiens"
        name = r["Characteristics[disease]"].capitalize()
        tissue = r["Characteristics[organism part]"].capitalize()
    wanted = [
        "filtered_feature_bc_matrix.h5",
        "matrix.mtx.gz",
        "barcodes.tsv.gz",
        "features.tsv.gz",
        "tissue_lowres_image.png",
        "scalefactors_json.json",
        "tissue_positions_list.csv",
        "tissue_positions.csv",
        "tissue_positions.parquet",
    ]

    def clean(s):
        return s.split("/")[-1] in wanted and not ("__MACOSX" in s)

    if f.path.endswith(".zip"):
        with zipfile.ZipFile(f.path) as z:
            files = {
                s.split("/")[-1]: z.read(s)
                for s in z.namelist()
                if clean(s)
                and not (pr.endswith("14058") and s.endswith(".gz"))
                and z.getinfo(s).file_size < 400 * 10**6
            }
    else:
        with tarfile.open(f.path, "r|gz") as z:
            files = {
                i.name.split("/")[-1]: z.extractfile(i).read()
                for i in z
                if i.isfile() and clean(i.name) and i.size < 400 * 10**6
            }
    if "filtered_feature_bc_matrix.h5" in files:
        b, gs, X = read_h5(io.BytesIO(files["filtered_feature_bc_matrix.h5"]))
    else:
        with tempfile.TemporaryDirectory(dir=prior.M) as tt:
            sub = {}
            for name0 in ["matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"]:
                p = Path(tt) / name0
                p.write_bytes(files[name0])
                sub[name0] = str(p)
            b, gs, X = matrix(pd.DataFrame(dict(name=list(sub), path=list(sub.values()))))
    ps = files.get("tissue_positions_list.csv") or files.get("tissue_positions.csv")
    if "tissue_positions.parquet" in files:
        import duckdb

        with tempfile.NamedTemporaryFile(dir=prior.M, suffix=".parquet") as tmp:
            tmp.write(files["tissue_positions.parquet"])
            tmp.flush()
            con = duckdb.connect(config={"threads": 1})
            v = (
                con.execute("select * from read_parquet(?)", [tmp.name])
                .df()
                .set_index("barcode")
                .loc[b]
            )
        sel = v.in_tissue.to_numpy() == 1
        save(
            gsm,
            pr,
            "Visium HD",
            tissue,
            name,
            X[sel],
            gs,
            v.loc[sel, ["array_col", "array_row"]].values,
            minimum=(10, 5),
            source="8 µm bins",
            grid="square",
        )
        return
    if not ps:
        a = position(
            d[d.projects.eq("GEO/GSE318039") & d.name.str.contains("positions")].path.iloc[0]
        )
        assert pd.Index(b).isin(a.index).all()
        save(
            gsm,
            pr,
            "Visium",
            tissue,
            name,
            X,
            gs,
            np.c_[a.loc[b, 3], a.loc[b, 2] * np.sqrt(3)] * 0.5,
            source="Barcode lattice",
        )
        return
    facts(
        gsm,
        pr,
        tissue,
        name,
        X,
        gs,
        b,
        ps,
        files.get("scalefactors_json.json"),
        files.get("tissue_lowres_image.png"),
    )


def hca(k):
    q = d[d.projects.str.startswith("HCA/" + k)]
    pr = q.projects.iloc[0]
    for i, r in enumerate(q[q.name.str.contains("positions")].itertuples()):
        try:
            stub = r.name.split("_", 1)[0]
            s = q[q.name.str.startswith(("ST_" if k == "4c8e" else "") + stub + "_")]
            if k == "425c":
                b, g, X = read_h5(s[s.name.str.endswith(".h5")].path.iloc[0])
                key = stub
                tissue = "Liver"
                name = "Liver tissue"
            else:
                b, g, X = matrix(s)
                key = "BRAIN-" + str(i + 1).zfill(2)
                tissue = "Brain"
                name = "Multiple sclerosis" if stub.startswith("MS") else "Control"
            facts(key, pr, tissue, name, X, g, b, r.path)
        except Exception:
            traceback.print_exc()


if __name__ == "__main__":
    for k in sys.argv[1:]:
        if k in ["425c", "4c8e"]:
            hca(k)
            continue
        pr = "ArrayExpress/E-MTAB-" + k if len(k) == 5 else "GEO/GSE" + k
        q = d[d.projects.eq(pr) & d.name.str.endswith((".zip", ".tar.gz"))]
        for i, (_, f) in enumerate(q.iterrows()):
            try:
                archive(i, f, pr)
            except Exception:
                print("FAIL", f["name"])
                traceback.print_exc()
