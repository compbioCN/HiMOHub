from ident import *
from concurrent.futures import ProcessPoolExecutor
import multiprocessing


def one(m):
    t = tech(m)
    f = m["file_id"]
    if t is None:
        return None
    t = t[t.barcode.ne("")].drop_duplicates("barcode", keep=False)
    t["source"] = m["project"]
    t["file_id"] = f
    t["library"] = rows[f]["name"]
    return t


if __name__ == "__main__":
    fi = Path(".tmp/barcoded.pkl")
    if not fi.exists():
        with ProcessPoolExecutor(5, mp_context=multiprocessing.get_context("fork")) as e:
            a = pd.concat(
                list(
                    e.map(
                        one,
                        [
                            x
                            for x in u.values()
                            if x["file_id"] in ids and rows[x["file_id"]]["format"] in ("mtx", "h5")
                        ],
                    )
                ),
                ignore_index=True,
            )
        a.to_pickle(fi)
    A = pd.read_pickle(fi)
    print("n", len(A), flush=True)
    d = pd.read_pickle(".tmp/hlca.pkl")
    z = d[d.passqc & d.study.ne("Kaminski_2020")].copy()
    z["barcode"] = z.barcode.map(trim)
    z = z[z.barcode.ne("")].drop_duplicates(["study", "sample", "barcode"], keep=False)
    b = A.merge(
        z[["study", "sample", "barcode", "unit", "local"]], on="barcode", suffixes=("", "_h")
    )
    n = (
        b.groupby(["study", "sample", "source", "file_id", "unit", "library"], observed=True)
        .size()
        .reset_index(name="shared")
    )
    n = n.merge(
        z.groupby(["study", "sample"], observed=True).size().reset_index(name="ref"),
        on=["study", "sample"],
    )
    n = n.merge(A.groupby("unit").size().reset_index(name="tech"), on="unit")
    n["fraction"] = n.shared / np.minimum(n.ref, n.tech)
    n = n.sort_values("fraction", ascending=False)
    n.to_csv("screen_barcodes.tsv.gz", sep="\t", index=False)
    print(
        n[["study", "sample", "library", "shared", "ref", "tech", "fraction"]]
        .head(18)
        .to_string(index=False),
        flush=True,
    )
    T = n[(n.shared >= 100) & (n.fraction >= 0.25)]
    T.to_csv("lung_candidates.tsv", sep="\t", index=False)
    print("targets", len(T))
    m = T[["unit", "study", "sample"]].merge(b, on=["unit", "study", "sample"])
    m.to_pickle(".tmp/lung_candidates.pkl")
