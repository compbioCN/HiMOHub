from mtx import *
import h5py, tarfile, zipfile


def h5(file):
    with h5py.File(file, "r") as h:
        a = h["matrix"]
        g = a["features"]["name"].asstr()[:]
        cb = a["barcodes"].asstr()[:]
        X = sp.csr_matrix(
            (a["data"][:], a["indices"][:], a["indptr"][:]), shape=tuple(a["shape"][:])[::-1]
        )
        if "feature_type" in a["features"]:
            i = a["features"]["feature_type"].asstr()[:] == "Gene Expression"
            g = g[i]
            X = X[:, i].tocsr()
    return X, g, cb


def read(k):
    n = files[k]["name"]
    path = loc(k)
    if n.endswith("zip"):
        with zipfile.ZipFile(path) as f:
            for a in f.infolist():
                if a.is_dir():
                    continue
                yield a.filename, f.open(a)
    else:
        with tarfile.open(path, "r|*", bufsize=4 << 20) as f:
            for a in f:
                if a.isfile():
                    yield a.name, f.extractfile(a)


def arun(k):
    n = files[k]["name"]
    d = {}
    cnt = 0
    with tempfile.TemporaryDirectory(dir=cache) as td:
        for j, (z, s) in enumerate(read(k)):
            if (
                "/._" in z
                or z.startswith("._")
                or re.search(r"raw_feature|raw_gene|unfiltered|raw_matrix", z, re.I)
            ):
                continue
            m = re.match(
                r"(.*?)(matrix\.mtx|barcodes\.tsv|features\.tsv|genes\.tsv|filtered_feature_bc_matrix\.h5)(?:\.gz)?$",
                z,
                re.I,
            )
            if not m:
                if j < 4:
                    print("MEMBER", n, z[:120], flush=True)
                continue
            q = m[1]
            f = m[2].lower()
            path = Path(td) / str(j)
            with open(path, "wb") as w:
                shutil.copyfileobj(s, w, 2 << 20)
            if f.endswith(".h5"):
                X, g, b = h5(path)
            else:
                if q not in d:
                    d[q] = {}
                m0 = d[q]
                m0[f] = path
                if not (
                    "matrix.mtx" in m0
                    and "barcodes.tsv" in m0
                    and {"genes.tsv", "features.tsv"} & m0.keys()
                ):
                    continue
                X, g, b = loadmtx(
                    m0["matrix.mtx"],
                    m0["barcodes.tsv"],
                    m0.get("genes.tsv", m0.get("features.tsv")),
                    False,
                )
                del d[q]
            if X.nnz / X.shape[0] < 150:
                omit("possible unfiltered droplets")
            uid = hashlib.sha256((k + "\t" + q).encode()).hexdigest()
            emit(k, X, g, b, id0=uid, source=q)
            cnt += 1
        if not cnt:
            omit("unpaired archive")


def wrapper(k):
    try:
        arun(k)
    except Exception as e:
        print("FAIL", k, files[k]["name"], str(e)[:120], flush=True)


if __name__ == "__main__":
    v = [
        k
        for k in files
        if files[k]["format"] in ("archive", "gzip+tar", "tar", "zip")
        and loc(k).exists()
        and not project(k).startswith(("HCA/566", "HCA/d13", "HCA/d3a"))
    ]
    used = {
        json.load(open(f / "meta.json"))["file_id"]
        for f in units.iterdir()
        if (f / "READY").exists()
    }
    with cf.ProcessPoolExecutor(2) as e:
        list(e.map(wrapper, sorted(set(v) - used, key=lambda k: -int(files[k]["bytes"]))))
