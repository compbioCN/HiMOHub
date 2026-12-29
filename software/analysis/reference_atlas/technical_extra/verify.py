from stage import *
import multiprocessing, concurrent.futures
from scipy import sparse as sp
import numpy as np, pandas as pd


def qa(path):
    d = path.parent
    a = json.loads((d / "meta.json").read_text())
    assert d.name == a["file_id"]
    o = pd.read_csv(d / "obs.tsv.gz", sep="\t", keep_default_na=False, dtype=str)
    g = (d / "genes.tsv").read_text().splitlines()
    x = sp.load_npz(d / "X.npz")
    assert g[0] == "gene" and x.shape == (len(o), len(g) - 1)
    assert x.dtype.kind == "i" and x.has_canonical_format and x.data.min() > 0
    assert (x.sum(1).A1 >= 500).all() and np.all(np.diff(x.indptr) >= 200)
    assert (
        np.all(o["mode"] == a["mode"])
        and a["mode"] in ("cell", "nucleus")
        and int(a["n_obs"]) == len(o)
    )
    assert np.all(np.diff(o["row"].astype("i8")) > 0)
    assert set(o.arm).issubset({"", "case", "control"})
    return dict(
        file_id=d.name,
        project=a["project"],
        mode=a["mode"],
        shape="x".join(map(str, x.shape)),
        n=len(o),
        genes=x.shape[1],
        nonzeros=x.nnz,
        ready=True,
        n_case=int((o.arm == "case").sum()),
        n_control=int((o.arm == "control").sum()),
        n_with_donor=int((o.donor != "").sum()),
        n_with_label=int((o.label != "").sum()),
        source_is_filtered=a["source_is_filtered"],
        assignment=a["assignment"],
    )


if __name__ == "__main__":
    ps = sorted(Path("units").glob("*/READY"))
    assert len(ps) == 88
    with concurrent.futures.ProcessPoolExecutor(
        4, mp_context=multiprocessing.get_context("fork")
    ) as pool:
        vals = list(pool.map(qa, ps))
    assert len({j["project"] for j in vals}) == 12 and sum(j["n"] for j in vals) == 975000
    save("qc.tsv", vals)
    p = (
        pd.DataFrame(vals)
        .groupby(["project", "mode"])[["n", "n_with_label", "n_with_donor", "n_case", "n_control"]]
        .sum()
    )
    p.to_csv("qc_summary.tsv", sep="\t")
    print(p.to_string())
