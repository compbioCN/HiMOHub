"""Build per-project sample frames using the official reference atlas filter. No atlas embedding or loadings read."""

from pathlib import Path
import os, csv, json
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

H = Path(__file__).resolve().parent
D = H.parents[1] / "reference_atlas/release"
os.chdir(H)
st = json.load(open("../../program_catalog/portal/explorer/studies.json"))
ids = {s["project"]: s["id"] for s in st}
u = pd.read_table(D / "units.tsv", dtype={"unit": str})
u["id"] = u.project.map(ids)
r = np.load(D / "analysis_rows.npy")
assert len(r) == 23031807 and (r[1:] > r[:-1]).all()
u["a"] = np.searchsorted(r, u.start)
u["b"] = np.searchsorted(r, u.stop)
u["keep"] = u.b - u.a
u["local"] = u.groupby("id", sort=False).keep.cumsum() - u.keep
assert u.keep.sum() == len(r)
u.to_csv("units.tsv", sep="\t", index=False)
cover = sp.load_npz(D / "measured_genes.npz").toarray()
np.save("cover", cover)
fields = [
    "arm",
    "cluster",
    "lineage",
    "tissue",
    "modality",
    "disease",
    "diagnosis_code",
    "site",
    "inflammation",
    "treatment",
]
with h5py.File(D / "HiMOHub.h5ad") as f:
    cat = {k: f["obs/" + k + "/categories"].asstr()[:].tolist() for k in fields}
    json.dump(cat, open("categories.json", "w"))
    g = f["var/symbol"].asstr()[:]
    Path("genes.txt").write_text("\n".join(g) + "\n")
    o = {k: f["obs/" + k + "/codes"][:][r] for k in fields}
    pr = f["obs/project/codes"][:][r]
    assert all(s["project"] == f["obs/project/categories"].asstr()[s["id"]] for s in st)
    donor = f["obs/donor/codes"][:][r]
    empty = np.where(f["obs/donor/categories"].asstr()[:] == "")[0]
    nz = ~np.isin(donor, np.r_[empty, -1])
    meta = []
    for id_, z in u.groupby("id", sort=True):
        out = Path("data") / str(id_)
        out.mkdir(exist_ok=True)
        j = np.concatenate([np.arange(a, b) for a, b in zip(z.a, z.b)])
        assert (pr[j] == id_).all() and len(j) == st[id_]["n"]
        np.savez(
            out / "cell.npz",
            **{k: v[j] for k, v in o.items()},
            unit=np.repeat(z.index.astype(np.int32).to_numpy(), z.keep.to_numpy()),
            row=r[j],
        )
        meta.append(
            dict(
                id=int(id_),
                project=st[id_]["project"],
                n=len(j),
                donors=len(np.unique(donor[j][nz[j]])),
                linked=int(nz[j].sum()),
            )
        )
    json.dump(meta, open("studies.json", "w"))
print("OK", len(u), len(st))
