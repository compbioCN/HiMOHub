from source_labels import *

out = []
for j in ("CD_ileum", "CD_ibdverse"):
    v = next(r for r in L if r["contrast"] == j)
    with h5py.File(man[v["file_id"]]["path"], "r") as f:
        o = f["obs"]
        for k in ("donor_id", "sample_id"):
            if j == "CD_ileum":
                continue
            a = get(o[k])
            primary = get(o["is_primary_data"]).astype(bool)
            other = next(r for r in L if r["contrast"] == "CD_ileum")
            with h5py.File(man[other["file_id"]]["path"], "r") as f2:
                ix = get(f2["obs/is_primary_data"]).astype(bool)
                b = set(get(f2["obs"][k])[ix])
            for scope, ok in [
                ("all", np.ones(len(a), bool)),
                ("primary_all_tissues", primary),
                ("primary_ileum", primary & (get(o["tissue"]) == "ileum")),
            ]:
                d = set(a[ok])
                out.append(
                    dict(field=k, scope=scope, n_ileum=len(b), n_ibdverse=len(d), shared=len(d & b))
                )
save("overlap.tsv", out)
