from pathlib import Path
import json, pandas as pd, numpy as np
from scipy.stats import false_discovery_control
from model import D, header, s, raw, custom, mat, view

p = D.parent
meta = pd.read_table(p / "studies.tsv")
data = []
for i in meta.id:
    data.append(json.loads((D / str(i) / "pairs.json").read_text()))
rows = [r for v in data for b in v for r in b["rows"]]
q = false_discovery_control([r["p"] for r in rows])
for z, r in zip(q, rows):
    r["q_global"] = float(z)
for i, v in enumerate(data):
    (D / str(i) / "pairs17.json").write_text(json.dumps(v, allow_nan=False))
for i in [0, 1, 10, 17, 23, 68, 86, 259]:
    a = raw(i)
    if len(a["labels"]):
        name = str(a["labels"][0])
        genes = s.programs(i)[name]
        for level in ["lineage", "subtype"]:
            _, ix, shape, _, _ = view(i, level)
            n, v = custom(i, level, genes)
            sums = mat(a["sums"][0], ix, shape)
            assert np.array_equal(n, mat(a["count"], ix, shape))
            np.testing.assert_allclose(v, sums, rtol=1e-6, atol=1e-6)
print("Matched", len(rows), int((q < 0.05).sum()))
