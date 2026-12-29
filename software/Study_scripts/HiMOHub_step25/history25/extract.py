"""Re-read the entire transcriptome for three CD studies and align the new matrices to the fixed V24 annotations."""

from pathlib import Path
import numpy as np, pandas as pd, sys

D = Path(__file__).resolve().parent
W = D.parent
R = D.parents[1]
O = D / "public"
Q = D / "private"


def main():
    sys.path.insert(0, str(W / "core24"))
    from core24.extract import read, V, studies, src

    meta, h = pd.read_pickle(W / "core24/private/sources.pkl")
    am = pd.read_table(R / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
    mp = am[am.platform == "GPL13158"].set_index("feature").symbol
    assert mp.index.is_unique
    expr = {}
    for code in studies:
        x = read(code, mp)
        if code == "100833":
            d = pd.read_pickle(V / "holdout/data/cd.pkl")[-1]
            d = d[d.active.notna()].copy()
            k = ["who", "site", "week"]
            a = d[k + ["active"]].join(x)
            ix = a.groupby(k).active.transform("nunique").eq(1)
            a = a[ix].groupby(k).mean().reset_index()
            assert meta[code][k].equals(a[k])
            x = a[x.columns]
        else:
            x = x.loc[meta[code].index]
        pd.testing.assert_frame_equal(x[h[code].columns], h[code])
        expr[code] = x
        print(code, x.shape, x.index.equals(meta[code].index), x.min().min(), x.max().max())
    pd.to_pickle((meta, expr), Q / "bulk.pkl")


if __name__ == "__main__":
    main()
