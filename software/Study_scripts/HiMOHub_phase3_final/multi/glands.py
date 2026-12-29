from hlib import *
import numpy as np, h5py
from scipy.sparse import csr_matrix

source = read("sources.tsv")
dinfo = []
spot = []
count = []
profiles = []
nomen = None
immune = [
    "B Cells",
    "IgA Plasma Cells",
    "IgG Plasma Cells",
    "CD4+ T Cells",
    "CD8+ Effector T Cells",
    "CD8+ Exhausted T Cells",
    "NK Cells",
    "M1 Macrophages",
    "M2 Macrophages",
    "Regulatory T Cells",
    "Dendritic Cells",
    "T Cell Progenitors",
]
panel = [s["symbol"] for s in read(p2 / "design/frozen_panel.tsv")]
seen = set()
for z in source:
    if not z["project"].startswith("CELLxGENE"):
        continue
    with h5py.File(local(z["filename"]), "r") as f:
        h = f["X"]
        o = f["obs"]
        assert h.attrs["encoding-type"] == "csr_matrix"
        X = csr_matrix((h["data"][:], h["indices"][:], h["indptr"][:]), shape=h.attrs["shape"])
        assert X.min() >= 0 and (X.data == np.rint(X.data)).all()
        X = X.astype(np.int64)
        X.sum_duplicates()
        X.eliminate_zeros()

        def get(k, group=o):
            y = group[k]
            if isinstance(y, h5py.Group):
                cc = np.asarray(y["categories"].asstr()[:], object)
                return np.where(y["codes"][:] < 0, "", cc[y["codes"][:]])
            return y[:]

        ids = f["var/_index"].asstr()[:]
        name = list(get("feature_name", f["var"]))
        freq = collections.Counter(name)
        if nomen is None:
            nomen = [(i, s if freq[s] == 1 else "") for i, s in zip(ids, name)]
        else:
            assert nomen == [(i, s if freq[s] == 1 else "") for i, s in zip(ids, name)]
        q = get("in_tissue") == 1
        pid, dx, site = get("donor_id"), get("disease"), get("tissue")
        assert set(site[q]) == {"labial gland"} and get("is_primary_data")[q].all()
        allcols = [k for k in o if k[0].isupper() and k not in ("Sample", "Block")]
        den = np.sum([get(k) for k in allcols], 0)
        scores = np.sum([get(k) for k in immune], 0) / np.where(den > 0, den, np.nan)
        countsum = X.sum(1).A1
        ok = (countsum >= 500) & (np.diff(X.indptr) >= 200) & np.isfinite(scores)
        rows_, cols_ = get("array_row"), get("array_col")
        for d in sorted(set(pid[q])):
            assert d not in seen
            seen.add(d)
            key = hashlib.sha256(("gland|" + d).encode()).hexdigest()[:16]
            mask = q & (pid == d)
            disease = set(dx[mask])
            ix = np.flatnonzero(mask & ok)
            code = (
                "case"
                if disease == {"Sjogren syndrome"}
                else "discordant_diagnosis"
                if len(disease) > 1
                else "outside_phenotype"
            )
            if code == "case" and len(ix) < 40:
                code = "few_spots"
            order = ix[np.argsort(scores[ix], kind="stable")]
            n = len(ix) // 4
            if code == "case" and scores[order[n - 1]] >= scores[order[-n]]:
                code = "tied_score"
            dinfo.append(
                [
                    z["project"],
                    z["file_id"],
                    key,
                    "|".join(sorted(disease)),
                    sum(mask),
                    len(ix),
                    code,
                    n if code == "case" else 0,
                ]
            )
            if code != "case":
                continue
            sets = {}
            for kind, ind in [("high", order[-n:]), ("low", order[:n])]:
                k = key + "_" + kind
                vals = X[ind].sum(0).A1
                count.append(vals)
                profiles.append([k, key, kind, len(ind), vals.sum(), float(scores[ind].mean())])
                sets.update({i: kind for i in ind})
            avail = [name.index(g) for g in panel if freq[g] == 1]
            cp = X[ix, :][:, avail].toarray()
            for u, i in enumerate(ix):
                spot.append(
                    [key, rows_[i], cols_[i], scores[i], sets.get(i, "middle"), countsum[i], *cp[u]]
                )
write("gland_donors.tsv", "project file_id donor labels tissue_spots qc status per_quartile", dinfo)
write("gland_profiles.tsv", "id donor area spots umi mean_immune_score", profiles)
write(
    "gland_positions.tsv.gz",
    "donor row col immune_score zone umi " + " ".join(name[i] for i in avail),
    spot,
)
write(
    "gland_counts.tsv.gz",
    "feature gene " + " ".join(v[0] for v in profiles),
    ([*p, *a] for p, a in zip(nomen, zip(*count))),
)
print(
    len(seen),
    len(profiles) // 2,
    len(spot),
    sum(z[3] for z in profiles),
    collections.Counter(x[-2] for x in dinfo),
)
