"""Support the exploratory paired-response analyses.

Run from the response directory with trusted local caches from the same fit.
"""

from pathlib import Path
import sys
import pickle

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from paired14 import a, arms, book, read

with open("paired14.pkl", "rb") as stream:
    X, P, G, U, C = pickle.load(stream)
with open("pairs.pkl", "rb") as stream:
    panel, sel = pickle.load(stream)

keys = ["A1049", "A1050", "A1051"]


def adjusted(xx, t):
    """Correlate ranks centered within each arm, then adjust across features."""

    def center(y, axis=None):
        return np.array(stats.rankdata(y, axis=axis), float) / len(y) - 0.5 - 0.5 / len(y)

    v = np.vstack([center(y, axis=0) for y in xx])
    b = np.concatenate([center(y) for y in t])
    r = b @ v / np.linalg.norm(b) / np.linalg.norm(v, axis=0)
    df = len(b) - len(xx) - 1
    p = 2 * stats.t.sf(abs(r / np.sqrt((1 - r * r) / df)), df)
    q = stats.false_discovery_control(p)
    return pd.DataFrame(dict(r=r, p=p, q=q), index=xx[0].columns).sort_values("p")


if __name__ == "__main__":
    for loc in ["skin", "blood"]:
        for w in [12, 1]:
            co = [X[d, loc, w] - X[d, loc, 0] for d in arms]
            t = [1 - P[d, "skin", 12] / P[d, "skin", 0] for d in arms]
            print(loc, w)
            print(adjusted(co, t).head().round(7))
    print("external validation")
    for k in keys:
        print(k, sel[k].value_counts().to_dict(), len(panel[k][2]))
    common = sorted(set.intersection(*(set(panel[k][2]) for k in keys)))
    xx = [panel[k][2][common] for k in keys]
    u = [sel[k].reindex(panel[k][2].index) for k in keys]
    print(adjusted(xx, u).head(10))
    print("genes")
    for k in keys:
        v = read("work/" + k + ".rank.tsv").set_index("gene")
        print(k, [z for z in U["PF036"] if z in v.index])
