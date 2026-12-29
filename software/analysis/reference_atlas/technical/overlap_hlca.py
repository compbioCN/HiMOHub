from staging import *
import h5py, pandas as pd, numpy as np

u = key("../meta/library_qc.tsv", "unit")
meta = [x for x in u.values() if x["file_id"].startswith("57ef2a") and not x["exclude"]]


def load_hlca():
    f = meta[0]["file_id"]
    h = here.parent / ".cache" / f
    with h5py.File(h, "r", locking=False) as z:
        o = z["obs"]
        x = o["_index"]
        n = len(x)
        idx = np.concatenate([x.asstr()[i : i + 150000] for i in range(0, n, 150000)])
        d = pd.DataFrame(dict(barcode=idx, primary=o["is_primary_data"][:]))
        for k in ("sample", "study", "dataset", "disease"):
            a = o[k]
            d[k] = pd.Categorical.from_codes(a["codes"][:], a["categories"].asstr()[:])
    d["unit"] = ""
    d["local"] = -1
    d["passqc"] = False
    for m in meta:
        t = pd.read_pickle(here.parent / "core/units" / m["unit"] / "obs.pkl")
        ix = t["row"].to_numpy()
        d.loc[ix, "unit"] = m["unit"]
        d.loc[ix, "local"] = np.arange(len(ix))
        d.loc[ix, "passqc"] = t.qc.values
    d.to_pickle(".tmp/hlca.pkl")
    return d


if __name__ == "__main__":
    d = pd.read_pickle(".tmp/hlca.pkl") if Path(".tmp/hlca.pkl").exists() else load_hlca()
    for study, z in d.groupby("study", observed=True):
        print(
            study,
            len(z),
            int(z.passqc.sum()),
            z.iloc[0].barcode,
            z.iloc[0]["sample"],
            z["sample"].nunique(),
            sep="\t",
        )
