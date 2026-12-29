"""Post hoc sensitivity for overlapping MP programs; separate gene lists."""

from common import *

assert v7
module = ["MP_T_01", "MP_NK_01", "MP_MonoMac_01"]
pool = set().union(*(set(programs[k]) for k in module))
panels = {}
for k in module:
    panels[k] = [g for g in programs[k] if sum(g in programs[c] for c in module) == 1]
panels["shared"] = [g for g in sorted(pool) if sum(g in programs[c] for c in module) == 3]
meta = {z["model"]: z for z in read("models")}
units = list(rows(A / "spatial_profiles.tsv"))
b = list(rows(B / "skin_pairs.tsv"))
g = list(rows(F / "multi/gland_profiles.tsv"))
pairs = [
    (
        "P237",
        loadmat(A / "spatial_sums.tsv.gz"),
        [
            (r["profile"], r["subject"], r["tissue_status"] == "lesion")
            for r in units
            if r["disease_id"] == "06.01"
        ],
    ),
    (
        "P426",
        loadmat(B / "skin_counts.tsv.gz", 1),
        [
            (r["gsm"], r["pair_id"], r["arm"] == "Lesional")
            for r in b
            if r["disease_group"] == "PsO"
        ],
    ),
    (
        "P689",
        loadmat(F / "multi/gland_counts.tsv.gz", 1),
        [(r["id"], r["donor"], r["area"] == "high") for r in g],
    ),
]
v = [x for x in rows(D / "spatial/units.tsv") if "GSE252545_" in x["contrast"]]
pairs.append(
    (
        "S" + d34[v[0]["contrast"]]["id"],
        loadmat(D / "spatial/counts_GSE252545.tsv.gz"),
        [(r["id"], r["unit"], r["case_indicator"] == "1") for r in v],
    )
)
out = []
for k, mat, obs in pairs:
    names, genes, y = mat
    idx = {g: i for i, g in enumerate(genes)}
    X = (rankdata(y, axis=1) - 0.5) * 100 / len(genes)
    for prog, group1 in panels.items():
        selected = [idx[u] for u in group1 if u in idx]
        a = {v: X[names.index(t), selected].mean() for t, v, g in obs if g}
        b = {v: X[names.index(t), selected].mean() for t, v, g in obs if not g}
        if k[0] == "P":
            assert a.keys() == b.keys()
            change = np.array([a[v] - b[v] for v in a])
            pos = sum(change > 0)
            delta = change.mean()
        else:
            pos = ""
            delta = np.mean(list(a.values())) - np.mean(list(b.values()))
        out.append(
            dict(
                model=k,
                contrast=meta[k]["contrast"],
                subset=prog,
                n1=len(a),
                n0=len(b),
                paired=int(k[0] == "P"),
                n_genes=len(selected),
                genes="|".join(genes[t] for t in selected),
                delta=delta,
                positive_pairs=pos,
            )
        )
save("distinct.tsv", out)
