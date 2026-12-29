from libraries import *
import shutil, tempfile, multiprocessing


def extract(i):
    p = Path(manifest[i]["path"])
    meta = h5[i]
    source = manifest[i]["projects"]
    result = dict(
        file_id=i,
        project=source,
        status="",
        n=0,
        nprimary="",
        nlabels=0,
        ndonor_codes=0,
        nsample_codes=0,
        label_key="",
        shape="",
        error="",
    )
    try:
        with tempfile.TemporaryDirectory() as tmp:
            if p.suffix == ".gz":
                t = Path(tmp) / "ann.h5ad"
                with gzip.open(p, "rb") as inp, open(t, "wb") as h:
                    shutil.copyfileobj(inp, h, 4 * 1024**2)
                p = t
            with h5py.File(p, "r", locking=False) as f:
                o = f["obs"]
                if isinstance(o, h5py.Dataset):
                    n = len(o)
                    ds = o[:]
                    o = {k: ds[k] for k in ds.dtype.names}
                    o["__categories"] = {
                        k: f["uns"][k + "_categories"]
                        for k in ds.dtype.names
                        if k + "_categories" in f["uns"]
                    }
                else:
                    n = len(o[o.attrs["_index"]])
                X = f["X"]
                shape = (
                    X.attrs.get("shape", X.attrs.get("h5sparse_shape"))
                    if isinstance(X, h5py.Group)
                    else X.shape
                )
                assert int(shape[0]) == n
                result.update(n=n, shape="x".join(map(str, shape)))

                def categorical(name, typ):
                    if not name or name not in o:
                        return [""], np.zeros(n, dtype=int)
                    ds = o[name]
                    if isinstance(ds, h5py.Group):
                        a = flat(ds["categories"])
                        b = ds["codes"][:].astype(int)
                    elif "__categories" in o and name in o["__categories"]:
                        a = flat(o["__categories"][name])
                        b = ds[:].astype(int)
                    else:
                        a, b = np.unique(ds[:], return_inverse=True)
                    assert len(b) == n
                    labels = [x.decode() if isinstance(x, bytes) else str(x) for x in a]
                    if typ in ("donor", "sample"):
                        labels = [
                            tag(source + ":" + x)
                            if x.lower() not in ["nan", "unknown", "", "na", "none"]
                            else ""
                            for x in labels
                        ]
                    b[b < 0] = len(a)
                    return labels + [""], b

                variants = dict(
                    cell_type=[
                        "Cell_type",
                        "label",
                        "cell_type",
                        "Cell Type",
                        "celltype",
                        "Cell type",
                        "celltype_pred",
                        "cell_type_annotation",
                    ],
                    donor=["donor_id", "patient_id"],
                    sample=["sanger_sample_id", "sample_id"],
                    primary=["is_primary_data"],
                    tissue=["tissue"],
                    disease=["disease"],
                )
                c = {}
                nums = np.zeros(n, np.int64)
                extent = 1
                to_unpack = []
                for k, options in variants.items():
                    name = meta[k + "_column"] or next((v for v in options if v in o), "")
                    vals, b = categorical(name, k)
                    if k == "cell_type":
                        result["label_key"] = name
                        result["nlabels"] = len({vals[u] for u in np.unique(b)} - {""})
                    if k in ("donor", "sample"):
                        result["n" + k + "_codes"] = len({vals[u] for u in np.unique(b)} - {""})
                    if k == "primary" and name:
                        result["nprimary"] = sum(
                            int((b == x).sum())
                            for x, v in enumerate(vals)
                            if v.lower() in ["true", "1"]
                        )
                    c[k] = vals
                    to_unpack.append((k, extent, len(vals)))
                    nums += b * extent
                    extent *= len(vals)
                    assert extent < 2**63
                pos, counts = np.unique(nums, return_counts=True)
                out = []
                for r, t in zip(pos, counts):
                    vals = {k: c[k][(r // v) % u] for k, v, u in to_unpack}
                    out.append(dict(file_id=i, project=source, **vals, n=int(t)))
                result.update(status="ok")
                return result, out
    except Exception as e:
        result.update(status="review", error=type(e).__name__ + " " + str(e)[:160])
        return result, []


if __name__ == "__main__":
    ids0 = sorted(
        [i for i, x in h5.items() if x["format"] == "h5ad"],
        key=lambda v: -int(manifest[v]["expected_bytes"])
        if manifest[v]["name"].endswith(".gz")
        else 0,
    )
    with concurrent.futures.ProcessPoolExecutor(
        6, mp_context=multiprocessing.get_context("fork")
    ) as p:
        rows = []
        values = []
        for f in concurrent.futures.as_completed(p.submit(extract, i) for i in ids0):
            r, v = f.result()
            rows.append(r)
            values.extend(v)
            if len(rows) % 10 == 0 or r["status"] != "ok":
                print(len(rows), r["error"], flush=True)
    save("obs_index.tsv", sorted(rows, key=lambda x: x["file_id"]))
    save("obs_profiles.tsv.gz", sorted(values, key=lambda x: x["file_id"]))
    print(Counter(r["status"] for r in rows), len(values), sum(r["n"] for r in rows), flush=True)
