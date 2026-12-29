"""Review expression scales and joint per-donor annotation coverage without loading a full X."""

from q import *
from concurrent.futures import ProcessPoolExecutor, as_completed
import re, importlib.util, sys, time, traceback

os.environ.setdefault("HDF5_PLUGIN_PRELOAD", "::")
import h5py as h, numpy as np

spec = importlib.util.spec_from_file_location("himo_h5", phase / "scripts/05_h5.py")
dec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dec)


def look(f, path):
    mat = f[path]
    sparse = isinstance(mat, h.Group)
    x = mat["data"] if sparse else mat
    width = x.shape[0]
    if not width:
        raise ValueError("empty matrix")
    k = min(8192 if sparse else 1, max(1, width // 3))
    values = np.concatenate(
        [x[start : start + k].ravel() for start in (0, width // 2, max(0, width - k))]
    ).astype(float)
    kind = (
        "integer_like"
        if np.isfinite(values).all()
        and (values >= 0).all()
        and np.equal(values, np.floor(values)).all()
        and (values > 0).any()
        else "noncount_or_zero"
    )
    return (path, kind, len(values), np.min(values), np.max(values))


def read_matrix(r):
    dic = dict(
        file_id=r["file_id"],
        scale_review="pending",
        layer="",
        scale_details="",
        assay_terms="",
        suspension_terms="",
        error="",
    )
    if r["name"].endswith(".gz"):
        dic["scale_review"] = "metadata_only_gzip"
        return dic
    try:
        with dec.h5file(r) as f:
            results = []
            for path in ("layers/counts", "layers/count", "layers/raw_counts", "raw/X", "X"):
                if path in f:
                    params = look(f, path)
                    results.append(params)
                    if params[1] == "integer_like":
                        break
            dic.update(
                layer=results[-1][0],
                scale_review=results[-1][1],
                scale_details="|".join("%s,%s,%d,%g,%g" % i for i in results),
            )
            for column, k in [("assay", "assay_terms"), ("suspension_type", "suspension_terms")]:
                path = "obs/" + column + "/categories"
                if path in f:
                    dic[k] = cat([dec.txt(x) for x in f[path][:]])
    except Exception as e:
        dic["error"] = str(type(e).__name__) + ": " + str(e)[:180]
    return dic


if __name__ == "__main__":
    allrecords = query(
        """select h.*,a.name,a.expected_bytes,COALESCE(a.review_path,a.original_path) as path from ff join v_assets a using(file_id) join h5_inventory h using(file_id) where format='h5ad' and h.status='ok' order by file_id"""
    )
    for obj in allrecords:
        p = Path(obj["path"])
        if not p.is_absolute():
            obj["path"] = str(phase / p)
    with ProcessPoolExecutor(5) as ex:
        records = list(ex.map(read_matrix, allrecords))
    write("h5ad_check.tsv", records)
    print(collections.Counter(r["scale_review"] for r in records))
