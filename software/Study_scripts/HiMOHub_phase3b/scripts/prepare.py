"""Create working matrices from saved donor counts. Never modify the input folders."""

import csv, numpy as np, os, sys, shutil
from scipy.sparse import load_npz
from pathlib import Path

cache = Path(os.environ["SC_CACHE"])
for x in sys.argv[1:]:
    src = Path(x)
    p = Path("analysis") / src.name
    p.mkdir(exist_ok=True)
    for k in (
        "summary.tsv",
        "qc.tsv",
        "pseudobulk.tsv",
        "features.tsv.gz",
        "counts.npz",
        "cell_types.tsv",
    ):
        if src.resolve() != p.resolve():
            shutil.copyfile(src / k, p / k)
    a = load_npz(p / "counts.npz")
    assert a.data.min() >= 0 and a.data.max() < 2**31 and np.all(a.data == np.floor(a.data))
    with open(cache / (p.name + ".bin"), "wb") as b:
        for i in range(0, a.shape[0], 64):
            a[i : i + 64].toarray().astype("<i4").tofile(b)
