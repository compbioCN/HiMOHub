from hlib import *
import numpy as np
from scipy.stats import t, false_discovery_control
from collections import Counter

results = []
design = []
used = []


def feature(names):
    freq = Counter(names)
    return [
        (s if freq[s] == 1 and s else (s or "unnamed") + " [row " + str(i + 1) + "]")
        .replace("\t", " ")
        .replace("\n", " ")
        .replace('"', "")
        .strip()
        for i, s in enumerate(names)
    ]


def num(u):
    try:
        return float(u)
    except (TypeError, ValueError):
        return np.nan


def fit(
    tag,
    path,
    dd,
    mod,
    site,
    role,
    scale,
    names,
    Y,
    arm,
    desc,
    ids,
    unit="specimen",
    cov=(),
    genes=None,
):
    n = len(arm)
    a = np.array(arm, float)
    assert set(a) == {0, 1} and min(Counter(a).values()) >= 3 and len(set(ids)) == len(ids) == n
    assert np.shape(Y) == (len(names), n)
    X = np.column_stack([np.ones(n), a, *cov])
    assert np.linalg.matrix_rank(X) == X.shape[1] and n - X.shape[1] >= 3
    H = np.linalg.pinv(X)
    h = np.sum(X * H.T, axis=1)
    assert max(h) < 0.999999
    y = np.array(Y, float)
    vec = np.array(feature(names))
    if genes is None:
        genes = [""] * len(y)
    keep = np.isfinite(y).all(1)
    if scale.startswith("log2_") and not scale.startswith("log2_change"):
        keep &= (y > 0).all(1)
        y = np.log2(np.where(y > 0, y, np.nan))
    z = y[keep]
    f = vec[keep]
    g = np.array(genes)[keep]
    b = z @ H.T
    resid = z - b @ X.T
    se = np.sqrt(((resid / (1 - h)) ** 2) @ (H[1] ** 2))
    k = se > 1e-10
    ef = b[k, 1]
    se = se[k]
    f = f[k]
    g = g[k]
    assert len(set(f)) == len(f) and len(f) > 0, tag
    df = n - X.shape[1]
    ci = t.ppf(0.975, df) * se
    p = 2 * t.sf(abs(ef / se), df)
    q = false_discovery_control(p)
    r = source[path]
    pr = r["project"]
    n1 = int(a.sum())
    n0 = n - n1
    for feat, gene, e, s, m, u, v in zip(f, g, ef, se, ci, p, q):
        results.append(
            [
                gene,
                feat,
                mod,
                pr,
                dd,
                dx[dd],
                site,
                tag,
                unit,
                n1,
                n0,
                e,
                s,
                e - m,
                e + m,
                u,
                v,
                scale,
                role,
                r["file_id"],
            ]
        )
    design.append([tag, pr, dd, n1, n0, X.shape[1], df, max(h), desc, path, len(names), len(f)])
    print(tag, n1, n0, len(names), len(f), sum(q < 0.05), flush=True)
    used.extend(
        [tag, hashlib.sha256((pr + "|" + str(identifier)).encode()).hexdigest()[:16], int(group)]
        for identifier, group in zip(ids, a)
    )
    np.savez_compressed(local(tag + ".npz"), X=X, Y=z[k])


def save(name):
    write(str(local(name + "_evidence.tsv.gz")), fields, results)
    write(
        str(local(name + "_contrasts.tsv")),
        "contrast project disease_id n1 n0 n_coef residual_df max_leverage description source_key n_input n_test",
        design,
    )
    write(str(local(name + "_units.tsv")), "contrast unit_id is_case", used)
