"""Attach the unit-specific source-feature counts and mark verified files ready for serving."""

import time, sys
from build import W, H, units, cover, genes, studies, np, json
import h5py, anndata as ad

O = W / "h5ad"
features = np.load(W / "features_per_unit.npy", mmap_mode="r")
assert features.shape == cover.shape


def seal(i):
    fn = O / f"{i}.h5ad"
    done = O / f"{i}.ready"
    if not fn.is_file():
        return False
    if done.is_file() and done.stat().st_mtime_ns >= fn.stat().st_mtime_ns:
        return True
    ids = [k for k, *_ in units[i]]
    col = cover[ids].any(0)
    counts = features[ids][:, col].T
    assert np.array_equal(counts > 0, cover[ids][:, col].T)
    with h5py.File(fn, "r+") as h:
        assert np.array_equal(counts > 0, h["varm/measured_by_unit"][:])
        if "n_source_features" in h["varm"]:
            del h["varm"]["n_source_features"]
        ad.io.write_elem(
            h["varm"],
            "n_source_features",
            counts,
            dataset_kwargs={"compression": "gzip", "compression_opts": 1},
        )
        h["uns/scale"][()] = (
            "Sum of log1p expression per 10000 for source features mapped to each symbol. See varm.n_source_features."
        )
        h["uns/missing"][()] = (
            "Use obs.unit and uns.unit_names to mask unmeasured entries with varm.measured_by_unit. A unit denotes a source matrix, not a donor."
        )
    a = ad.read_h5ad(fn, backed="r")
    assert np.array_equal(counts, a.varm["n_source_features"])
    assert np.array_equal(np.asarray(genes)[col], a.var_names.values)
    assert a.n_obs == studies[i]["n"]
    assert "n_source_features" in a.uns["scale"]
    assert not {"row", "barcode", "patient", "donor", "sample"}.intersection(a.obs.columns)
    assert a.obs_names.is_unique and a.X.format == "csc"
    assert np.array_equal(np.diff(a.X._indptr), a.var.n_positive.to_numpy())
    assert {x for x in a.obs["unit"]} == set(a.uns["unit_names"])
    a.file.close()
    done.write_text(str(fn.stat().st_size))
    print(i, fn.stat().st_size, time.asctime(), flush=True)
    return True


if __name__ == "__main__":
    wait = "--wait" in sys.argv
    for _ in range(360):
        todo = [i for i in range(260) if not seal(i)]
        if not todo or not wait:
            break
        time.sleep(5)
    print("remaining", todo)
    assert not todo
