from pathlib import Path
import json, re
import pandas as pd, numpy as np
from scipy import stats

H = Path(__file__).resolve().parent
R = H.parents[1]
W = R / "clinical_and_agent_studies"
V = R / "response_endotypes"
B = W / "biology29"
C = W / "clinical29"
S = V / "core28"
A = W / "review/f9v2/evidence"


def tbl(d, k):
    n = (
        {B: "public/Inflammation29_", S: "public/Transfer28_", C: "public/Clinical29_", A: ""}[d]
        + k
        + ".tsv"
    )
    a = pd.read_table(d / n)
    a.attrs["origin"] = str((d / n).relative_to(R))
    return a


def b(k):
    return tbl(B, k)


def s(k):
    return tbl(S, k)


def c(k):
    return tbl(C, k)


def a(k):
    return tbl(A, k)


def pick(d, k):
    return pd.read_pickle(d / "private" / (k + ".pkl"))
