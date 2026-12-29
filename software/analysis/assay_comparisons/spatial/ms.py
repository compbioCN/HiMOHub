from common import *
import io, tarfile, shutil
from scipy.io import mmread
from scipy.sparse import csr_matrix
import scipy.io._fast_matrix_market as fm

fm.PARALLELISM = 2
p = "GEO/GSE174647"
v, w = files[p][:2]
if not all((work / z).exists() for z in ("matrix.mtx", "genes.tsv", "barcodes.tsv")):
    with tarfile.open(toid(v), "r|gz") as f:
        for z in f:
            if z.isfile() and z.name in (
                "ST_counts/matrix.mtx",
                "ST_counts/genes.tsv",
                "ST_counts/barcodes.tsv",
            ):
                dest = work / z.name.split("/")[-1]
                with dest.open("wb") as dst:
                    shutil.copyfileobj(f.extractfile(z), dst, 1024**2)
ann = list(csv.DictReader(io.TextIOWrapper(content(w))))
ids = [r.strip() for r in (work / "barcodes.tsv").open()]
gn = [r.strip().split("\t")[0] for r in (work / "genes.tsv").open()]
assert len(ids) == len(ann) == len(set(ids)) and ids == [r["spot_name"] for r in ann]
print(len(ids), len(gn), len(set(gn)))
x = mmread(work / "matrix.mtx", spmatrix=True).tocsc()
assert x.shape == (len(gn), len(ids)) and x.min() >= 0
n = x.sum(0).A1
nf = np.diff(x.indptr)
print(
    "match",
    np.mean(n == [int(r["nCount_spatial"]) for r in ann]),
    np.mean(nf == [int(r["nFeature_spatial"]) for r in ann]),
)
keep = (n >= 500) & (nf >= 200)
keys = {}
a = []
b = []
for j, z in enumerate(ann):
    if not keep[j]:
        continue
    key = z["donor_pseud"], z["group"]
    if key not in keys:
        keys[key] = len(keys)
    a.append(keys[key])
    b.append(j)
op = csr_matrix((np.ones(len(a), np.int64), (a, b)), shape=(len(keys), len(ids)))
Y = (op @ x.T).toarray()
print(len(keys), sum(keep), n[keep].sum())
blocks(
    "GSE174647",
    gn,
    [[p, v["file_id"], u, g, "GM", n, ""] for (u, g), n in zip(keys, op.sum(1).A1)],
    Y,
)
