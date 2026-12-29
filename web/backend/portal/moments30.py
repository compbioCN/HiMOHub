from pathlib import Path
import json, numpy as np, collections

W = Path(__file__).resolve().parents[1]
D = W / "index"
l = json.loads((D / "labels.json").read_text())
a = np.load(D / "data.npy", mmap_mode="r")
m = []
for i in range(260):
    ids = [j for j, (s, k, n, c) in enumerate(l) if s == i and k == "lineage"]
    m.append((i, "", ids))
    m.extend((i, l[j][2], [j]) for j in ids)
o = np.lib.format.open_memmap(D / "coexpr.npy", "w+", "f4", (len(m), len(a)))
for st in range(0, len(a), 250):
    z = a[st : st + 250]
    for ix, (i, k, ids) in enumerate(m):
        X = z[:, ids[0], :2] if len(ids) == 1 else z[:, ids, :2].sum(1)
        o[ix, st : st + len(X)] = X[:, 0] / np.where(X[:, 1] >= 10, X[:, 1], np.nan)
o.flush()
(D / "coexpr.json").write_text(json.dumps([v[:2] for v in m]))
print(o.shape)
