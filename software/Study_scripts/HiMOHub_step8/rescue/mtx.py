from meta import *


def names(path, n, which="gene"):
    with fopen(path) as f:
        lines = [s.rstrip("\r\n") for s in f]
    if len(lines) == n + 1:
        head = lines.pop(0)
    elif len(lines) == n:
        head = ""
    else:
        omit("length mismatch " + str(which) + " " + str((len(lines), n)))
    sep = "\t" if "\t" in lines[0] else "," if "," in lines[0] else None
    if not sep:
        return [s.strip('"') for s in lines]
    idx = 0
    if which == "gene":
        head = [s.lower().strip('"') for s in head.split(sep)]
        c = [i for i, g in enumerate(head) if g in ["gene", "symbol", "gene_name", "gene_symbol"]]
        if c:
            idx = c[0]
        elif lines[0].strip('"').startswith("ENSG"):
            idx = 1
    return [s.split(sep)[idx].strip('"') for s in lines]


def loadmtx(path, B, G, trans, cached=False):
    with tempfile.TemporaryDirectory(dir=cache) as tmp:
        out = str(path) + ".mtx" if cached else tmp + "/arr"
        if cached:
            r, c, z = map(int, open(str(path) + ".shape").read().split())
        else:
            z0 = subprocess.run([str(cache / "mtx"), str(path), out], stdout=subprocess.PIPE)
            if z0.returncode:
                omit("mtx_error_" + str(z0.returncode))
            r, c, z = map(int, z0.stdout.split())
        v = np.memmap(out, mode="r", dtype=np.int32, shape=(z, 3))
        s = (r, c) if trans else (c, r)
        g = names(G, s[1])
        a, b = (0, 1) if trans else (1, 0)
        if np.all(v[1:, a] >= v[:-1, a]):
            ptr = np.searchsorted(v[:, a], np.arange(s[0] + 1, dtype="i4")).astype("i4")
            X = sp.csr_matrix((v[:, 2].copy(), v[:, b].copy(), ptr), shape=s)
        else:
            X = sp.coo_matrix((v[:, 2], (v[:, a], v[:, b])), shape=s).tocsr()
        bc = names(B, s[0], "bc")
        return X, g, bc


def dorun(k):
    try:
        if (units / k / "READY").exists():
            return
        f = files[k]
        p = project(k)
        B, G = f["barcode_file"], f["gene_file"]
        if not B or not G:
            y = profiles[p]
            pref = f["name"].split("_")[0]
            B = next((t for t in y if files[t]["name"].startswith(pref + "_barcodes_")), None)
            G = next((t for t in y if files[t]["name"].startswith(pref + "_features_")), None)
            if not G or not B:
                omit("missing associated feature or barcode")
        if not all(loc(t).is_file() for t in [B, G, k]):
            omit("pending inputs")
        X, g, b = loadmtx(
            loc(k), loc(B), loc(G), f["mtx_check"] == "transposed_check", p == "GEO/GSE137029"
        )
        if X.nnz / X.shape[0] < 150:
            omit("possible unfiltered droplets")
        emit(k, X, g, b)
    except Exception as e:
        print("FAIL", k, files[k]["name"], str(e)[:120], flush=True)


if __name__ == "__main__":
    selected = sys.argv[1:]
    v = [
        k
        for k in files
        if any(project(k).startswith(s) for s in selected) and files[k]["format"] == "mtx"
    ]
    with cf.ProcessPoolExecutor(int(os.environ.get("NPROC", 3))) as e:
        list(e.map(dorun, sorted(v, key=lambda k: int(files[k]["bytes"]))))
