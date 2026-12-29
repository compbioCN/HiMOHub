from cells import *
import tarfile


def read(k):
    if (units / k / "READY").exists():
        return
    try:
        p = project(k)
        if p == "GEO/GSE169136":
            t = tarfile.open(loc(k))
            member = next(i for i in t if i.name.endswith("/matrix.tsv"))
            f = t.extractfile(member)
        else:
            f = open(loc(k), "rb")
        bc = f.readline().decode().rstrip().split("\t")[1:]
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            s = tmp + "/arr"
            with subprocess.Popen(
                [str(cache / "sparser"), s, "9"], stdin=subprocess.PIPE, stdout=subprocess.PIPE
            ) as z:
                z.stdin.write(b"x\n")
                shutil.copyfileobj(f, z.stdin, 1 << 20)
                z.stdin.close()
                n, v = map(int, z.stdout.read().split())
            genes = [g.strip().strip('"') for g in open(s + ".gene")]
            X = sp.csr_matrix(
                (
                    np.fromfile(s + ".val", "<f4"),
                    np.fromfile(s + ".ix", "<i4"),
                    np.fromfile(s + ".ptr", "<i8"),
                ),
                shape=(len(genes), n),
            )
            assert X.nnz == v
            emit(k, X.T.tocsr(), genes, bc)
    except Exception as e:
        print("FAIL", k, files[k]["name"], str(e)[:90], flush=True)


v = [
    k
    for k in files
    if (project(k) == "GEO/GSE169136" and files[k]["format"] == "archive")
    or (project(k).startswith("HCA/2d55") and "molecules" in files[k]["name"])
    or project(k).startswith("OMIX/")
]
with cf.ProcessPoolExecutor(3) as e:
    list(e.map(read, v))
