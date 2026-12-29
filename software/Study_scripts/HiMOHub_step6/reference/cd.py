from source_labels import *

ids = {}
pr = {}
for j in ("CD_ileum", "CD_ibdverse", "CD_activity"):
    v = next(r for r in R if r["contrast"] == j)
    pr[j] = v["project"]
    q = {r["donor"]: r["arm"] for r in rd(path(j) / "qc.tsv") if int(r["kept"]) >= 100}
    with h5py.File(man[v["file_id"]]["path"], "r") as f:
        o = f["obs"]
        g = lambda k: get(o[k])
        ix = g("is_primary_data").astype(bool)
        names = g("donor_id")[ix]
        ds = {d for d in set(names) if dig(pr[j] + "|" + d) in q}
        status = g("disease")[ix]
        print(
            j,
            "dual labels",
            len(ds & set(names[status == "normal"]) & set(names[status == "Crohn disease"])),
            len(ds),
        )
        ix2 = g("tissue")[ix] == "ileum"
        ids[j] = {"donor": ds}
        ok = np.fromiter((i in ds for i in names), dtype=bool) & ix2
        for k in ("sample_id", "observation_joinid", "_index"):
            ids[j][k] = set(g("index" if k not in o else k)[ix][ok])
        print(Counter(zip(status[ok], g("author_inflammation_status")[ix][ok])))
for a, b in itertools.combinations(ids, 2):
    for k in ids[a]:
        x = ids[a][k]
        y = ids[b][k]
        print(a, b, k, len(x), len(y), len(x & y))
