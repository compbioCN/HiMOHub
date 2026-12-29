from pathlib import Path
import csv, json
import pandas as pd
from scipy.stats import false_discovery_control
from omics import service as om

D = Path(__file__).resolve().parent
out = D / "programs"
out.mkdir(exist_ok=True)
rows = []
for f in sorted((D / "ora").glob("*.json")):
    r = om.keys[f.stem]
    z = {k: r.get(k, "") for k in ["project", "site", "disease", "assay", "name"]}
    for t in json.loads(f.read_text()):
        rows.append(dict(key=f.stem, **z, **t))
q = false_discovery_control([v["p"] for v in rows])
lookup = {}
for v, j in zip(rows, q):
    v["global_q"] = float(j)
    lookup.setdefault(v["program"], []).append(v)
names = sorted(lookup)
for i, k in enumerate(names):
    data = sorted(lookup[k], key=lambda x: (x["p"], x["key"]))
    (out / (str(i) + ".json")).write_text(json.dumps(data, allow_nan=False))
(out / "index.json").write_text(json.dumps(names))
pd.DataFrame(rows).to_csv(D / "assay_enrichment.tsv.gz", sep="\t", index=False)
print(len(names), len(rows), sum(q < 0.05), [t for t in names if "Interferon" in t])
