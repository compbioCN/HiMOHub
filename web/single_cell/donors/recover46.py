"""Recover complete valid reference atlas count strata before applying model eligibility criteria."""

from pathlib import Path
import os, sys, json, multiprocessing
import numpy as np, pandas as pd, scipy.sparse as sp

D = Path(__file__).resolve().parent
C46 = D.parents[1] / "study_models/clinical"
sys.path.insert(0, str(C46))
import prepare as p46

cat = json.loads((C46 / "models.json").read_bytes())["projects"]


def study(i):
    specs, vals, x, M, cov = p46.quantities(i)
    valid = {r["key"]: r for r in cat[str(i)]["contrasts"]}
    for j, (spec, (g, don, case, ref, site, mode)) in enumerate(zip(specs, vals)):
        cid = f"c46_{i}_{j}"
        if cid not in valid:
            continue
        d = x[x[j] >= 0].copy()
        d["group"] = d[j]
        d["sid"] = d.groupby(["group", "donor"]).ngroup()
        meta = d[["group", "donor", "sid"]].drop_duplicates().set_index("sid").sort_index()
        assert (
            len(meta) == meta.index.nunique()
            and d.n.sum() == (g >= 0).sum() == valid[cid]["profiles"]
        )
        terms = pd.DataFrame(
            {
                "sid": np.tile(d.sid, 3),
                "cluster": np.r_[
                    d.cluster.values,
                    d.cluster.str.split(".").str[0].values,
                    np.full(len(d), "Total"),
                ],
                "n": np.tile(d.n, 3),
            }
        )
        grp = terms.groupby(["sid", "cluster"])
        op = sp.csr_matrix(
            (np.ones(len(terms), "i8"), (grp.ngroup(), np.tile(d.index, 3))),
            shape=(grp.ngroups, len(x)),
        )
        y = (op @ M).tocsr()[:, cov]
        assert y.max() < 2**31 and y.min() >= 0
        z = grp.n.sum().reset_index().join(meta, on="sid")
        z["row"] = np.arange(len(z))
        z["depth"] = y.sum(1).A1
        part = D / "restore46/matrices" / cid
        part.mkdir(exist_ok=True, parents=True)
        p46.write(z, part / "strata.tsv")
        p46.write(pd.DataFrame({"gene": p46.gene_labels[cov]}), part / "genes.tsv")
        assert (part / "genes.tsv").read_bytes() == (
            C46 / "matrices" / cid / "genes.tsv"
        ).read_bytes()
        sp.save_npz(part / "pb.partial.npz", y.astype("i4"), compressed=False)
        (part / "pb.partial.npz").replace(part / "pb.npz")
    return i


if __name__ == "__main__":
    os.umask(0o077)
    with multiprocessing.get_context("fork").Pool(6) as pool:
        for i in pool.imap_unordered(study, sorted(map(int, cat))):
            print(i, flush=True)
