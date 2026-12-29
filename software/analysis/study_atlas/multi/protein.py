from hlib import *
import numpy as np

samples = {}
batch = collections.defaultdict(set)
info = collections.defaultdict(set)
ab = collections.defaultdict(dict)
labels = collections.defaultdict(set)
with open(asset("aifi_altra_sound-life_olink.csv")) as f:
    r = csv.reader(f)
    h = next(r)
    assert h[10] == "olink.NPX_norm" and h[12] == "olink.LOD_norm"
    for z in r:
        if z[13] not in ("ACPA+ Early RA (ERA)", "Control (HC1)", "Control (HC2)") or z[25] != "0":
            continue
        pid = z[15]
        g = "case" if z[13].endswith("(ERA)") else "control"
        samples[pid] = (g, z[2], z[16], z[20])
        batch[z[2]].add(g)
        info[pid].add((z[0], *samples[pid]))
        k = z[6]
        assert pid not in ab[k]
        ab[k][pid] = z[10], z[12]
        labels[k].add((z[4], z[5], z[7]))
print(
    "samples",
    len(samples),
    collections.Counter(len(x) for x in info.values()),
    "assays",
    len(labels),
    collections.Counter(len(x) for x in labels.values()),
)
assert all(len(x) == 1 for x in info.values())
ids = [i for i in samples if len(batch[samples[i][1]]) == 2]
print("used", len(ids), collections.Counter((samples[i][0], samples[i][1]) for i in ids))
features = []
mat = []
approved = {r["Symbol"] for r in read(p2 / "design/gene_reference.tsv")}
for k, vals in ab.items():
    if len(labels[k]) != 1 or any(s not in vals for s in ids):
        continue
    panel, assay, uid = next(iter(labels[k]))
    try:
        v = np.array([vals[i] for i in ids], float)
    except ValueError:
        continue
    if not np.isfinite(v).all() or np.std(v[:, 0]) == 0:
        continue
    below = v[:, 0] < v[:, 1]
    gene = assay if assay in approved else ""
    features.append(
        [
            k,
            gene,
            panel,
            assay,
            uid,
            len(ids),
            sum(below),
            np.median(v[:, 1]),
            sum(below) / len(ids),
        ]
    )
    mat.append([k, *v[:, 0]])
print("used assays", len(mat), "approved gene labels", sum(bool(q[1]) for q in features))
write(
    "protein_annotation.tsv",
    "assay_id gene panel assay uniprot_id n n_below_lod median_lod fraction_below_lod",
    features,
)
write("work/protein_samples.tsv", "sample arm batch age sex", [(i, *samples[i]) for i in ids])
write("work/protein.tsv", "assay_id " + " ".join(ids), mat)
