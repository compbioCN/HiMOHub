from matrix import *
import concurrent.futures


def files(g):
    gs = "GEO/GSE" + g
    mat = sorted(
        [
            r
            for r in Y[gs]
            if r["category"] == "result"
            and r["name"].startswith("GSM")
            and r["format"] in ("mtx", "10x_h5", "text_or_table")
        ],
        key=lambda x: x["name"],
    )
    return mat


def stage(r):
    tag = r["file_id"]
    if r["format"] == "mtx":
        assert r["mtx_match"] == "dimensions_match", r
        cp(r["barcode_file"])
        cp(r["feature_file"])
        a = mtx(tag)
        return r["name"], a.shape, a.nnz
    return cp(tag).name


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as work:
        for job in work.map(stage, [r for g in sys.argv[1:] for r in files(g)]):
            print(job, flush=True)
