from common import *
import anndata as ad, h5py
from concurrent.futures import ThreadPoolExecutor

cache = Path(os.environ.get("H7_TMP", here / ".h7-staging"))
known = {r["state"]: r for r in read("states/states.tsv")}


def update(f):
    out = next(read(f))
    j = out["contrast"]
    fname = "cells/" + j + ".h5ad"
    n = int(out["profiles"])
    ids = np.zeros(n, "i2")
    stable = np.zeros(n, bool)
    with h5py.File(fname, "r+") as a:
        obs = a["obs"]
        labels = obs["lineage/categories"].asstr()[:].tolist()
        ix = obs["lineage/codes"][:]
        exc = obs["exclusive_row"][:]
        eligible = obs["eligible_donor"][:] & exc
        for pf in sorted(cache.glob("*." + j + ".labels.npz")):
            lin = pf.name.split(".")[0]
            z = np.load(pf)
            u = z["idx"]
            states = z["state"]
            assert np.all(ix[u] == labels.index(lin)) and np.all(ids[u] == 0)
            assert all(lin + "." + str(k) in known for k in np.unique(states))
            ids[u] = states
            stable[u] = known[lin + ".1"]["stable"] == "1"
        columns = obs.attrs["column-order"].tolist()
        for name, d in [("state_id", ids), ("state_stable", stable)]:
            if name not in obs:
                obs.create_dataset(name, data=d, compression="lzf")
            else:
                obs[name][:] = d
            obs[name].attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})
            if name not in columns:
                columns.append(name)
        obs.attrs["column-order"] = np.array(columns, dtype=h5py.string_dtype())
        out.update(
            source_block=_getblock(j),
            state_rows=int((ids > 0).sum()),
            unique_state_rows=int(((ids > 0) & exc).sum()),
            eligible_states=int(((ids > 0) & eligible).sum()),
            stable_states=int((stable & eligible).sum()),
            file=fname,
        )
    z = ad.read_h5ad(fname, backed="r")
    assert z.shape == (n, 1509) and np.array_equal(z.obs.state_id.to_numpy(), ids)
    z.file.close()
    return out


blocks = {a["job"]: a["block"] for a in read("inventory/jobs.tsv")}


def _getblock(j):
    return blocks[j]


with ThreadPoolExecutor(3) as e:
    info = list(e.map(update, sorted(Path("cells").glob("index_*.tsv"))))
assert len(info) == 30
save("cells/shards.tsv", info)
print(
    len(info),
    {
        k: sum(int(r[k]) for r in info)
        for k in (
            "profiles",
            "non_reused",
            "usable",
            "state_rows",
            "unique_state_rows",
            "eligible_states",
            "stable_states",
        )
    },
)
