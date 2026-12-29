from ingest import *
import h5py


def read_strings(g):
    if isinstance(g, h5py.Dataset):
        return g.asstr()[:]
    codes = g["codes"][:]
    key = g["categories"].asstr()[:]
    return np.where(codes >= 0, key[codes], "")


def extract(r):
    with h5py.File(r.path) as f:
        if "spatial" not in f["obsm"] or f["X"].attrs.get("encoding-type") != "csr_matrix":
            raise ValueError("ineligible matrix")
        if "array_col" not in f["obs"] and r.idx == 1760:
            raise ValueError("no spatial grid")
        x = f["X"]
        obs, cols = map(int, x.attrs["shape"])
        if f["obsm/spatial"].shape[0] != obs:
            raise ValueError("invalid coordinates")
        genes = read_strings(f["var"].get("feature_name", f["var/_index"])).astype("str")
        assert len(genes) == cols
        a = np.zeros(cols)
        b = a.copy()
        n = a.copy()
        lo = np.full(cols, np.inf)
        hi = np.full(cols, -np.inf)
        for j in range(0, len(x["data"]), 5000000):
            v = x["data"][j : j + 5000000].astype(float)
            g = x["indices"][j : j + 5000000]
            assert np.isfinite(v).all() and g.min() >= 0 and g.max() < cols
            a += np.bincount(g, weights=v, minlength=cols)
            b += np.bincount(g, weights=v * v, minlength=cols)
            n += np.bincount(g, minlength=cols)
            np.minimum.at(lo, g, v)
            np.maximum.at(hi, g, v)
        assert n.max() <= obs
        lo[n < obs] = np.minimum(0, lo[n < obs])
        hi[n < obs] = np.maximum(0, hi[n < obs])
        keep = np.ones(cols, dtype=bool)
        if "feature_is_filtered" in f["var"]:
            keep &= ~f["var/feature_is_filtered"][:].astype(bool)
        genes = genes[keep]
        mean = a[keep] / obs
        sd = np.sqrt(np.maximum(0, b[keep] / obs - mean**2))
        k = r.file_id[:16]
        key = f"{r.idx}_{k}"
        top = ", ".join(
            genes[j] + " (" + format(mean[j], ".4g") + ")" for j in np.argsort(-mean)[:3]
        )
        np.savez_compressed(
            here / "detail" / (key + ".npz"),
            feature=genes,
            n=np.full(len(genes), obs),
            mean=mean,
            sd_population=sd,
            minimum=lo[keep],
            maximum=hi[keep],
        )
        obj = dict(
            idx=int(r.idx),
            assay=r.assay,
            project=r.project,
            source=r.name,
            kind="Spatial feature means",
            features=int(len(genes)),
            columns=obs,
            top=top,
            method="Deposited H5AD X feature means over spatial capture locations including sparse zeros. Excludes features marked as filtered. No donor inference.",
            selection="Spatial coordinates required",
            observed=obs * len(genes),
            file_id=r.file_id,
            key=key,
        )
        savejs(here / "record" / (key + ".json"), obj)
        return obj


if __name__ == "__main__":
    d = files().query("category=='result' and ext=='h5ad' and assay=='Spatial RNA' and idx!=1769")
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda r: job(r, extract), d.sort_values("expected_bytes").itertuples()))
