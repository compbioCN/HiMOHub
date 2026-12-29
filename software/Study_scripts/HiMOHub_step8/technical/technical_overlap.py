from scan_lung import *
from scipy import sparse as sp
from validate_pairs import project, cos
import tarfile, gzip, io

ids0 = [x for x in u.values() if x["source"] == "technical" and not x["exclude"]]


def val(m):
    try:
        f = m["file_id"]
        r = rows[f]
        if r["format"] == "mtx_tar":
            with gzip.open(cache / f, "rb") as s, tarfile.open(fileobj=s, mode="r|*") as tf:
                for item in tf:
                    if (
                        not item.isfile()
                        or "/raw/" in item.name.lower()
                        or item.name.split("/")[-1].split(".")[0] != "barcodes"
                    ):
                        continue
                    a = tf.extractfile(item).read()
                    if a.startswith(b"\x1f\x8b"):
                        a = gzip.decompress(a)
                    b = np.array(a.decode().splitlines())
                    assert len(b) == int(r["input_barcodes"])
                    q = pd.read_pickle(here.parent / "core/units" / m["unit"] / "obs.pkl")
                    j = np.flatnonzero(q.qc.values)
                    return pd.DataFrame(
                        dict(unit=m["unit"], row=j, barcode=[trim(i) for i in b[q.row.values[j]]])
                    )
            raise ValueError("no barcodes")
        if r["format"] not in ("mtx", "h5") or m["project"] == "GEO/GSE136831":
            return None
        return tech(m)
    except Exception as e:
        print("barcode error", m["file_id"], e, flush=True)
        return None


def pairset(A):
    A = A[["unit", "row", "barcode"]].copy()
    A = A[A.barcode.ne("")].drop_duplicates(["unit", "barcode"], keep=False)
    unit, uk = pd.factorize(A.unit)
    barcode, bk = pd.factorize(A.barcode)
    X = sp.csr_matrix((np.ones(len(A), "i4"), (unit, barcode)), shape=(len(uk), len(bk)))
    Y = sp.triu(X @ X.T, k=1).tocoo()
    ns = np.diff(X.indptr)
    keep = (Y.data >= 100) & (Y.data >= np.minimum(ns[Y.row], ns[Y.col]) * 0.25)
    v = []
    for a, b, x in zip(Y.row[keep], Y.col[keep], Y.data[keep]):
        i, j = uk[a], uk[b]
        v.append(
            dict(
                ua=i,
                ub=j,
                pa=u[i]["project"],
                pb=u[j]["project"],
                file_a=rows[u[i]["file_id"]]["name"],
                file_b=rows[u[j]["file_id"]]["name"],
                shared=x,
                na=ns[a],
                nb=ns[b],
            )
        )
    return pd.DataFrame(v)


if __name__ == "__main__":
    pkl = Path(".tmp/tech_barcoded.pkl")
    A = pd.read_pickle(".tmp/barcoded.pkl")[["unit", "row", "barcode"]]
    print("first", len(A), flush=True)
    p = pairset(A)
    p.to_csv("first_tech_candidates.tsv", sep="\t", index=False)
    if not pkl.exists():
        old = set(A.unit)
        rest = [m for m in ids0 if m["unit"] not in old]
        with ThreadPoolExecutor(4) as p:
            list(
                p.map(
                    cp,
                    [
                        mtx[x["file_id"]]["barcode_file"]
                        for x in rest
                        if rows[x["file_id"]]["format"] == "mtx"
                    ],
                )
            )
        print("staged", len(rest), flush=True)
        with ProcessPoolExecutor(5, mp_context=multiprocessing.get_context("fork")) as pool:
            A = pd.concat([A, *list(pool.map(val, rest))], ignore_index=True)
        A.to_pickle(pkl)
    A = pd.read_pickle(pkl)
    print("full", len(A), A.unit.nunique(), flush=True)
    p = pairset(A)
    p.to_csv("technical_pairs.tsv", sep="\t", index=False)
    print(
        p[["pa", "pb", "shared"]]
        .groupby(["pa", "pb"])
        .sum()
        .sort_values("shared", ascending=False)
        .head(20)
    )
