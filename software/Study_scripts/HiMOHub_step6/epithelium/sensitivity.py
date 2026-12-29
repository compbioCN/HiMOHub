"""Generalization to an age-imbalanced pediatric cohort; robust shifts under an alternative reference."""

from common import *
import h5py

a = json.load(open(M / "donors.json"))
(r,) = read(F / "fine/analysis/CD_child/summary.tsv")
(src,) = [v for v in read(I / "tables/manifest.tsv") if v["file_id"] == r["file_id"]]


def col(k):
    ds = f["obs/" + k]
    if isinstance(ds, h5py.Group):
        return ds["categories"].asstr()[:][ds["codes"][:]]
    return ds.asstr()[:] if ds.dtype.kind in "SO" else ds[:]


with h5py.File(src["path"]) as f:
    info = set(
        zip(col("donor_id"), col("development_stage"), col("sex"), col("disease"), col("batch"))
    )
assert len({u[0] for u in info}) == len({u[-1] for u in info}) == len(info) == 15
m = {
    hashlib.sha256((r["source"] + "|" + donor).encode()).hexdigest()[:20]: dict(
        age=int(age.split("-")[0]), sex=sex, cd=diag == "Crohn disease"
    )
    for donor, age, sex, diag, _ in info
}
u = a["CD_child"]
for r in u:
    r.update(m[r["who"]])
    assert (r["state"] == "case") == r["cd"]
X = np.array([r["cd"] for r in u])
age = np.array([r["age"] for r in u])
male = np.array([r["sex"] == "male" for r in u])
Y = np.log2(1 + np.array([1e6 * r["gene"] / r["umi"] for r in u]))
covs = {
    "unadjusted": [],
    "sex": [male],
    "age_sex": [age, male],
    "age_sex_depth": [age, male, [np.log2(r["umi"]) for r in u]],
}
out = []
for name, cov in covs.items():
    out.append(
        dict(
            dataset="CD_child",
            test=name,
            n_CD=X.sum(),
            n_normal=(~X).sum(),
            median_age_CD=np.median(age[X]),
            median_age_normal=np.median(age[~X]),
            min_age_CD=min(age[X]),
            max_age_CD=max(age[X]),
            min_age_normal=min(age[~X]),
            max_age_normal=max(age[~X]),
            **fit(Y, X, *cov),
        )
    )
adjust(out)
save("pediatric.tsv", out)


def full(job, keys):
    folder = F / "fine/analysis" / job
    labels = list(read(folder / "pseudobulk.tsv"))
    columns = [r["ensembl"] for r in read(folder / "features.tsv.gz")]
    p = sparse.load_npz(folder / "counts.npz").tocsr()
    e = grp(
        [dict(r, row=i) for i, r in enumerate(labels) if r["lineage"].startswith("Epithelial|")],
        "donor",
    )
    d = {
        k: np.asarray(p[[z["row"] for z in v]].sum(axis=0)).ravel()
        for (k,), v in e.items()
        if k in keys
    }
    return d, columns


checks = []
for block, jobs in [("A", ["CD_ileum"]), ("B", ["CD_ibdverse", "CD_activity"])]:
    u = a[block]
    features = None
    px = {}
    for job in jobs:
        m, c = full(job, {r["who"] for r in u})
        if features is not None:
            assert c == features and all(np.array_equal(m[d], px[d]) for d in set(m) & set(px))
        features = c
        px.update(m)
    raw = np.stack([px[r["who"]] for r in u])
    idx = features.index("ENSG00000185008")
    assert list(raw[:, idx]) == [r["gene"] for r in u]
    # Geometric-mean reference of strictly positive genes in this block, excluding target.
    valid = (raw > 0).all(0)
    valid[idx] = False
    ref = raw[:, valid].astype(float)
    size = np.median(ref / np.exp(np.log(ref).mean(0)), axis=1)
    size *= np.median(raw.sum(1) / size)
    y = np.log2(1 + 1e6 * raw[:, idx] / size)
    lab = np.array([r["state"] for r in u])
    age = np.array([r["age"] for r in u])
    male = np.array([r["sex"] == "male" for r in u])
    for x1, x0 in [("inflamed", "normal"), ("uninflamed", "normal"), ("inflamed", "uninflamed")]:
        ix = (lab == x1) | (lab == x0)
        checks.append(
            dict(
                dataset=block,
                group1=x1,
                group0=x0,
                n1=(lab == x1).sum(),
                n0=(lab == x0).sum(),
                n_reference=valid.sum(),
                **fit(y[ix], lab[ix] == x1, male[ix], age[ix]),
            )
        )
adjust(checks)
save("reference.tsv", checks)
# Independent cohort checks restricted to the common observed age range. Exact ranks, unadjusted.
exec_rows = []
for sample, sel in [("full", None), ("age_overlap", None)]:
    t = a["CD_child"]
    if sample == "full":
        sel = np.ones(len(t), bool)
    else:
        sel = np.array([9 <= r["age"] <= 12 for r in t])
    z = X[sel]
    v = Y[sel]
    ranks = rankdata(v)
    statistic = lambda idx: np.mean(ranks[idx]) - np.mean(ranks[~idx])
    observed = statistic(z)
    stats = np.asarray(
        [
            statistic(np.isin(np.arange(len(z)), ix))
            for ix in itertools.combinations(range(len(z)), int(z.sum()))
        ]
    )
    exec_rows.append(
        dict(
            subset=sample,
            n_CD=z.sum(),
            n_normal=(~z).sum(),
            difference_log_CPM=np.mean(v[z]) - np.mean(v[~z]),
            rank_difference=observed,
            permutations=len(stats),
            p_exact=np.mean(abs(stats) >= abs(observed) - 1e-10),
        )
    )
save("pediatric_ranks.tsv", exec_rows)
