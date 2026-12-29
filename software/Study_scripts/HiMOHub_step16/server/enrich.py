from scipy.stats import hypergeom, false_discovery_control
from pathlib import Path
import numpy as np, json, pandas as pd, hashlib
from portal.version15 import model_index

p = Path(__file__).resolve().parent
out = p / "enrichment"
out.mkdir(exist_ok=True)
names = pd.read_table(p.parents[1] / "HiMOHub_step14/atlas13/names.tsv")
genes, models, offset, index, values = model_index()
x = sorted({g for v in names.genes for g in v.split("|") if g in genes})
vs = [[g for g in s.split("|") if g in genes] for s in names.genes]
k = len(models)
mat = np.zeros((k, len(x)), dtype="i1")
for j, g in enumerate(x):
    a, b = offset[genes[g] : genes[g] + 2]
    m = values[a:b]
    mat[index[a:b], j] = np.where(m[:, 4] < 0.05, np.sign(m[:, 0]), 2)
N = np.bincount(index, minlength=k)
hit = np.where(values[:, 4] < 0.05, np.sign(values[:, 0]), 0)
n = {z: np.bincount(index[hit == z], minlength=k) for z in (-1, 1)}
loc = {g: i for i, g in enumerate(x)}
by = np.zeros((len(x), len(vs)), dtype="i2")
for i, s in enumerate(vs):
    by[[loc[a] for a in s], i] = 1
sizes = (mat != 0) @ by
counts = {z: (mat == z) @ by for z in n}
ps = {z: hypergeom.sf(c - 1, N[:, None], sizes, n[z][:, None]) for z, c in counts.items()}
meta = []
for i, m in enumerate(models):
    assert m["genes"] == N[i]
    rows = []
    for j, s in enumerate(vs):
        if sizes[i, j] < 5:
            continue
        for z in (1, -1):
            members = " | ".join(a for a in s if mat[i, loc[a]] == z)
            rows.append(
                dict(
                    program=names.name[j],
                    direction="Up" if z > 0 else "Down",
                    background=int(N[i]),
                    hits=int(n[z][i]),
                    overlap=int(counts[z][i, j]),
                    measured=int(sizes[i, j]),
                    p=ps[z][i, j],
                    genes=members,
                )
            )
    if rows:
        for row, q in zip(rows, false_discovery_control([t["p"] for t in rows])):
            row["q"] = float(q)
        rows.sort(key=lambda r: (r["p"], -r["overlap"]))
    fname = hashlib.sha256(m["key"].encode()).hexdigest()
    (out / (fname + ".json")).write_text(
        json.dumps(dict(background=int(N[i]), rows=rows), allow_nan=False)
    )
    meta.append(m | dict(tests=len(rows), significant=sum(r["q"] < 0.05 for r in rows)))
pd.DataFrame(meta).to_csv(p / "enrichment.tsv", sep="\t", index=False)
print(len(meta), sum(z["tests"] for z in meta))
