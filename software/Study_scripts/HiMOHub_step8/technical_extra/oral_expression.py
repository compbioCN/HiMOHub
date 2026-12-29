from stage import *
import pandas as pd, numpy as np
from scipy import sparse as sp

pairs = pd.read_csv("oral_pairs.tsv.gz", sep="\t", dtype={"unit": str})
for (a, b), h in pairs.groupby(["file_extra", "file_tech"]):
    p = ROOT / "units" / a
    q = ROOT.parent / "technical/units" / b
    ga = (p / "genes.tsv").read_text().splitlines()[1:]
    gb = (q / "genes.tsv").read_text().splitlines()[1:]
    X = sp.load_npz(p / "X.npz")[h.row_extra.to_numpy()]
    Y = sp.load_npz(q / "X.npz")[h.row.to_numpy()]
    if ga != gb:
        _, ia, ib = np.intersect1d(ga, gb, return_indices=True)
        X = X[:, ia]
        Y = Y[:, ib]
    print(a[:9], b[:9], len(h), len(ga), len(gb), X.shape[1], (X != Y).nnz, flush=True)
