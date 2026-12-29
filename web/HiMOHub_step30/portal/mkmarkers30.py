"""Transpose all accepted marker arrays for symbol-wise lookup. Layout matches data.npy exactly."""

from pathlib import Path
from numpy.lib.format import open_memmap
import numpy as np, json, collections

W = Path(__file__).resolve().parents[1]
D = W / "index"
labels = json.loads((D / "labels.json").read_text())
a = np.load(D / "data.npy", mmap_mode="r")
idx = collections.defaultdict(list)
for j, (i, l, g, n) in enumerate(labels):
    idx[i, l].append(j)
fp = D / "rankings.tmp.npy"
out = open_memmap(fp, "w+", "f4", (len(a), len(labels), 4))
src = [
    (cols, np.load(W / "sc30" / "stats" / f"{k}_{l}.npy", mmap_mode="r"))
    for (k, l), cols in idx.items()
]
assert all(list(range(c[0], c[-1] + 1)) == c and r.shape == (len(c), 4, len(a)) for c, r in src)
N = 0
for j in range(0, len(a), 512):
    block = out[j : j + 512]
    for c, r in src:
        block[:, c[0] : c[-1] + 1] = r[:, :, j : j + 512].transpose(2, 0, 1)
    N += np.isfinite(block[:, :, 0]).sum()
    if j % 4096 == 0:
        print(j, N)
assert N == 512343634
out.flush()
for c, r in src:
    assert np.array_equal(
        out[::829, c[0] : c[-1] + 1], r[:, :, ::829].transpose(2, 0, 1), equal_nan=True
    )
fp.replace(D / "rankings.npy")
print("OK", N)
