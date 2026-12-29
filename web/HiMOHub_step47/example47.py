from pathlib import Path
import json, sys, collections, csv
import numpy as np

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent / "HiMOHub_step30/bulk31"))
import service_bk31 as b

k = "m612_ab32b57551b8"
r = json.loads((D.parent / "HiMOHub_step44/matrix/groups.json").read_text())[k]
if not r["donors"]:
    r["donors"] = json.loads((D.parent / "HiMOHub_step46/donor_overlay.json").read_text())[k]
print(str(r)[:500])
idx = []
a = []
for g in ["Atopic Dermatitis", "Healthy Control"]:
    for j in r["fields"]["Disease"][g]:
        idx.append(j - 1)
        a.append([f"S{len(idx):02d}", g, "D" + str(r["donors"][j - 1])])
assert len(set(t[2] for t in a)) == 18
_, _, meta = b.resolve({"idx": 612, "key": k})
x, ids, genes = b.values(k, meta)
count = collections.Counter(g.upper() for g in genes if g)
with open(D / "sample/bulk.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["Gene"] + [t[0] for t in a])
    for j, g in enumerate(genes):
        if g and count[g.upper()] == 1 and np.isfinite(x[j, idx]).all():
            w.writerow([g.upper()] + [format(float(y), ".7g") for y in x[j, idx]])
with open(D / "sample/groups.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "group", "donor"])
    w.writerows(a)
