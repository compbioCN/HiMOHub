import ctypes

ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
import os

os.environ["NUMPY_MADVISE_HUGEPAGE"] = "0"
from base import *
import numpy as np, scipy.sparse as sp, h5py

p = Path(os.environ["SC_CACHE"])


def cat(d):
    if isinstance(d, h5py.Group):
        return d["categories"].asstr()[:][d["codes"][:]]
    return d.asstr()[:]


D = Path("ibd")
D.mkdir(exist_ok=True)
m = {r["individual_id"]: r for r in rows(p / "1c8ad1")}
s = {r["sanger_sample_id"]: r for r in rows(p / "fb69bb")}
mm = {r["individual_id"]: r for r in rows(p / "b8f530")}
ss = {r["sanger_sample_id"]: r["individual_id"] for r in rows(p / "3b89b4")}
sm = {r["sanger_sample_id"]: r["biopsy_type"] for r in rows(p / "172ef2")}


def h(d):
    return hashlib.sha256(("IBDverse|" + d).encode()).hexdigest()[:20]


print(
    "overlap",
    len(set(s) & set(ss)),
    sum(ss[x] != s[x]["individual_id"] for x in set(s) & set(ss)),
    flush=True,
)
with h5py.File(p / "5f1c37.h5ad") as f:
    o = f["obs"]
    k = o["sanger_sample_id"]
    samples = k["categories"].asstr()[:]
    assert set(samples) == set(ss)
    t = o["predicted_labels"]
    lev = t["categories"].asstr()[:]
    u = k["codes"][:].astype("i8")
    v = t["codes"][:].astype("i8")
    assert min(u) >= 0 and min(v) >= 0
    tc = o["tissue"]
    tis = tc["categories"].asstr()[:][tc["codes"][:]]
    assert (
        tis
        == np.array(
            [{"rectum": "r", "blood": "blood", "terminal ileum": "ti"}[sm[x]] for x in samples]
        )[u]
    ).all()
    tab = np.bincount(u * len(lev) + v, minlength=len(samples) * len(lev)).reshape(
        len(samples), len(lev)
    )
    write(
        D / "tissue_cell_counts.tsv.gz",
        (
            dict(
                donor=h(ss[x]),
                status=mm[ss[x]]["disease_status"],
                tissue=sm[x],
                cluster=t0,
                cells=int(tab[i, j]),
                same_sample=int(x in s),
            )
            for i, x in enumerate(samples)
            for j, t0 in enumerate(lev)
        ),
    )
    print("tissue", tab.sum(), flush=True)
with h5py.File(p / "94c01a.h5ad") as f:
    o = f["obs"]
    k = o["sanger_sample_id"]
    samples = k["categories"].asstr()[:]
    assert set(samples) == set(s)
    t = o["label"]
    lev = t["categories"].asstr()[:]
    u = k["codes"][:].astype("i8")
    v = t["codes"][:].astype("i8")
    assert min(u) >= 0 and min(v) >= 0
    gene = cat(f["var/gene_symbols"])
    ens = cat(f["var/_index"])
    assert len(set(ens)) == len(ens)
    mt = np.array([x.startswith("MT-") for x in gene])
    tg = set(candidates())
    gi = np.array([i for i, g in enumerate(gene) if g in tg and np.sum(gene == g) == 1])
    mat = f["layers/counts"]
    ptr = mat["indptr"][:].astype("i8")
    N, M = mat.attrs["shape"]
    G = len(lev)
    D0 = len(samples)
    stats = np.zeros((D0 * G, len(gi)), dtype="i8")
    nc = np.zeros(N, "i8")
    ok = np.zeros(N, bool)
    ng = np.zeros(N, "i8")
    key = u * G + v
    for i in range(0, N, 4096):
        j = min(N, i + 4096)
        sl = slice(ptr[i], ptr[j])
        val = mat["data"][sl]
        assert (val >= 0).all() and (val == np.floor(val)).all()
        X = sp.csr_matrix(
            (val.astype("i8"), mat["indices"][sl], ptr[i : j + 1] - ptr[i]), shape=(j - i, M)
        )
        X.sum_duplicates()
        X.eliminate_zeros()
        a = nc[i:j] = X.sum(1).A1
        b = ng[i:j] = np.diff(X.indptr)
        keep = ok[i:j] = (a >= 500) & (b >= 200) & (X[:, mt].sum(1).A1 <= 0.2 * a)
        np.add.at(stats, key[i:j][keep], X[keep][:, gi].toarray())
    assert np.array_equal(nc, o["total_counts"][:])
    assert np.array_equal(ng, o["n_genes_by_counts"][:])
    n = np.bincount(key[ok], minlength=D0 * G)
    umi = np.bincount(key[ok], nc[ok], minlength=D0 * G).astype("i8")

    def obs():
        for i, x in enumerate(samples):
            z = s[x]["individual_id"]
            a = m[z]
            group = "control" if a["disease_status"] == "Healthy" else a["ti_ses_inflamed"]
            hdr = dict(
                donor=h(z),
                cohort=s[x]["cohort"],
                arm=group,
                sex=a["sex"],
                agebin=a["age_binned_10"],
            )
            for j in range(G):
                l = i * G + j
                if n[l]:
                    yield dict(
                        **hdr,
                        cell_type=lev[j],
                        cells=n[l],
                        umi=umi[l],
                        **dict(zip(gene[gi], stats[l])),
                    )

    write("ibd/subset.tsv.gz", obs())
    print("ileum", N, ok.sum(), G, len(samples), len(gi), flush=True)
