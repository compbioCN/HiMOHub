from shared import *
import numpy as np
from scipy.stats import t, chi2, false_discovery_control
from itertools import combinations

programs = {z["program"]: z["symbols"].split() for z in rd("scripts/programs.tsv")}


def groups(it, *keys):
    d = defaultdict(list)
    for r in it:
        d[tuple(r[x] for x in keys)].append(r)
    return d


def adjust(rows, p="p", q="q"):
    sub = [x for x in rows if x.get(p, "") != ""]
    for x in rows:
        x.setdefault(q, "")
    if sub:
        for x, v in zip(sub, false_discovery_control(np.array([float(x[p]) for x in sub]))):
            x[q] = v


def model(Z, s, cov):
    case = np.array([x["arm"] == "case" for x in s])
    if cov == "pair":
        diff = Z[case] - Z[~case]
        assert [a["pair"] for a in s if a["arm"] == "case"] == [
            a["pair"] for a in s if a["arm"] == "control"
        ]
        n = len(diff)
        if n < 3:
            raise ValueError("pair")
        return diff.mean(0), diff.std(0, ddof=1) / np.sqrt(n), n - 1
    if min(sum(case), sum(~case)) < 3:
        raise ValueError("n")
    X = [np.ones(len(s)), case]
    for key in cov.split("+"):
        if key == "none":
            continue
        v = np.array([x[key] for x in s])
        if key in ("age", "packyears"):
            v = v.astype(float)
            X.append(v - v.mean())
        else:
            X.extend(v == vs for vs in sorted(set(v))[1:])
    X = np.array(X).T
    df = len(s) - X.shape[1]
    Q, B = np.linalg.qr(X)
    A = np.linalg.solve(B, Q.T)
    h = 1 - (Q * Q).sum(axis=1)
    if np.min(h) < 1e-6 or df < 2 or np.linalg.cond(B) > 1e7:
        raise ValueError("rank")
    beta = A @ Z
    se = np.sqrt(np.sum(((Z - X @ beta) * (A[1] / h)[:, None]) ** 2, 0))
    return beta[1], se, df


def ci(b, se, df):
    half = se * t.ppf(0.975, df)
    return dict(effect=b, se=se, lo=b - half, hi=b + half, p=2 * t.sf(abs(b / se), df))
