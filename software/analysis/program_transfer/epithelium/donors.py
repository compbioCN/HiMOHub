"""Donor identity, anatomical status and release overlap without publishing any donor identifiers."""

from common import *
import h5py


def arr(ds):
    if isinstance(ds, h5py.Group):
        cats = ds["categories"].asstr()[:].tolist() + [""]
        return np.asarray(cats, dtype=object)[ds["codes"][:]]
    return ds.asstr()[:] if ds.dtype.kind in "SO" else ds[:]


def load(job):
    (summary,) = read(F / "fine/analysis" / job / "summary.tsv")
    (src,) = [r for r in read(I / "tables/manifest.tsv") if r["file_id"] == summary["file_id"]]
    with h5py.File(src["path"]) as f:
        names = [
            "donor_id",
            "sample_id",
            "disease",
            "is_primary_data",
            "tissue",
            "author_inflammation_status",
            "sex",
            "author_age_binned_10",
            "chip_lot",
            "bead_lot",
            "enzyme_lot_BLP",
            "gem_lot",
        ]
        obs = f["obs"]
        assert f["uns/title"][()] == b"IBDverse multitissue atlasing cohort"
        sel = np.flatnonzero(arr(obs["tissue"]) == "ileum")
        samples = list(dict.fromkeys(zip(*[arr(obs[k])[sel] for k in names])))
        assert len(samples) == len({r[0] for r in samples}) == len({r[1] for r in samples})
        for d, s, di, primary, tissue, st, sex, age, *lots in samples:
            if not primary:
                continue
            key = hashlib.sha256((summary["source"] + "|" + d).encode()).hexdigest()[:20]
            assert key not in profile
            profile[key] = dict(
                state="normal" if di == "normal" else st,
                sex=sex,
                age=int(age),
                **dict(zip(["chip", "bead", "enzyme", "gem"], lots)),
            )
        return samples


profile = {}
a, b = map(load, ["CD_ileum", "CD_ibdverse"])
ov = []
for name, select in [
    ("unfiltered", b),
    ("primary", [r for r in b if r[3]]),
    ("nonprimary", [r for r in b if not r[3]]),
]:
    row = dict(tissue="ileum", second_subset=name, n_A=len(a), n_B=len(select))
    for i, k in enumerate(["shared_donors", "shared_samples"]):
        row[k] = len({r[i] for r in a} & {r[i] for r in select})
        assert row[k] == (0 if name == "primary" else 70)
    ov.append(row)
save("overlap.tsv", ov)


def agg(job):
    a = cells(job)
    out = {}
    for (d,), rs in grp([r for r in a if r["lineage"] == "Epithelial"], "donor").items():
        c = rs[0]
        assert len(set(r["arm"] for r in rs)) == 1
        z = {
            "who": d,
            "pair": c.get("pair", ""),
            "cells": sum(r["cells"] for r in rs),
            "umi": sum(r["umi"] for r in rs),
            "gene": sum(r["gene"] for r in rs),
            "sub": {r["sub"]: [r["cells"], r["umi"], r["gene"]] for r in rs},
            "state": c["arm"],
        }
        assert len(z["sub"]) == len(rs)
        if c["kept"] < 100 or z["cells"] < 20 or z["umi"] < 10000:
            continue
        if job in ["CD_ileum", "CD_ibdverse", "CD_activity"]:
            z.update(profile[d])
            assert c["sex"] == z["sex"]
            assert (c["arm"] == "case") == (
                z["state"] != ("uninflamed" if job == "CD_activity" else "normal")
            )
        out[d] = z
    return out


a, b, c = map(agg, ["CD_ileum", "CD_ibdverse", "CD_activity"])
assert set(b) & set(c) == {d for d in c if c[d]["state"] == "inflamed"}
assert all(b[d] == c[d] for d in set(b) & set(c))
assert sum(r["cells"] for r in a.values()) == 63072
assert sum(r["cells"] for r in b.values()) == 160672
groups = {"A": list(a.values()), "B": list({**b, **c}.values())}
for j in ["CD_child", "CD_EP", "CD_paired", "CD_sigmoid", "UC_sigmoid"]:
    pop = list(agg(j).values())
    if j == "CD_paired":
        pairs = grp(pop, "pair")
        pop = [r for r in pop if len(pairs[(r["pair"],)]) == 2]
        assert len(pop) == 2 * len({r["pair"] for r in pop})
    groups[j] = pop
with open(M / "donors.json", "w") as f:
    json.dump(groups, f)
print([(k, Counter(r["state"] for r in g)) for k, g in groups.items()])
