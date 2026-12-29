"""Compare tissue dependence of two cell-pair rankings with the same myeloid denominator population."""

import numpy as np
import pandas as pd
from scipy import stats
from pathlib import Path

O = Path(__file__).parent
organs = ["Gut", "Lung", "Skin"]
a = pd.read_table(O / "allocation.tsv")


def save(x, k):
    x.to_csv(O / (k + ".tsv"), index=False, sep="\t", float_format="%.12g")


def summary(S, labels):
    g = [np.flatnonzero(labels == i) for i in organs]
    within = np.mean(
        [np.mean(S[r[:, None], r][np.triu_indices(len(r), 1)], axis=0) for r in g], axis=0
    )
    between = np.mean(
        [np.mean(S[ix[:, None], jx], axis=(0, 1)) for i, ix in enumerate(g) for jx in g[i + 1 :]],
        axis=0,
    )
    d = within - between
    return np.r_[within, between, d, d[0] - d[1]]


def run():
    rows = []
    allpairs = []
    C = pd.read_table(O / "programs.tsv")
    select = {
        "Dictionary": C.short,
        "Bulk": C[C.bulk_pan_q < 0.05].short,
        "Coordination": C[C.coordinated].short,
    }
    for label in select:
        for st, t in a[a.program.isin(select[label])].groupby("panel"):
            u = t.drop_duplicates("source").sort_values(["tissue", "source"])
            s = u.source.to_numpy()
            l = u.tissue.to_numpy()
            n = len(u)
            assert not u.source.duplicated().any()
            r = [t.pivot(index="source", columns="program", values=k).loc[s] for k in ("E", "T")]
            assert np.array_equal(r[0].isna(), r[1].isna())
            S = np.zeros((n, n, 2))
            for i, j in zip(*np.triu_indices(n, 1)):
                v = np.sum(r[0].iloc[[i, j]].notna().all(axis=0))
                assert v >= 6, (st, v)
                S[i, j] = S[j, i] = [
                    stats.spearmanr(p.iloc[i], p.iloc[j], nan_policy="omit").statistic for p in r
                ]
                allpairs.append([label, st, s[i], l[i], s[j], l[j], v, *S[i, j]])
            obs = summary(S, l)
            var = []
            for k in organs:
                vals = []
                for i in np.where(l == k)[0]:
                    yes = np.arange(n) != i
                    vals.append(summary(S[yes][:, yes], l[yes]))
                var.append(np.var(vals, axis=0, ddof=0) * (len(vals) - 1))
            se = np.sqrt(np.sum(var, axis=0))
            for i, k in enumerate(
                [
                    "Within E",
                    "Within T",
                    "Across E",
                    "Across T",
                    "Difference E",
                    "Difference T",
                    "E minus T",
                ]
            ):
                rows.append(
                    [
                        label,
                        st,
                        k,
                        n,
                        obs[i],
                        se[i],
                        obs[i] - 1.959964 * se[i],
                        obs[i] + 1.959964 * se[i],
                        2 * stats.norm.sf(abs(obs[i] / se[i])) if i >= 4 else np.nan,
                    ]
                )
    z = pd.DataFrame(
        rows, columns=["set", "panel", "measure", "sources", "estimate", "se", "lo", "hi", "p"]
    )
    q = z.p.notna()
    z.loc[q, "q"] = stats.false_discovery_control(z.loc[q, "p"])
    p = pd.DataFrame(
        allpairs,
        columns=["set", "panel", "first", "tissue1", "second", "tissue2", "programs", "E", "T"],
    )
    print(z.to_string(index=False))
    print(p.groupby("panel").programs.describe())
    save(z, "estimates")
    save(p, "pairs")


if __name__ == "__main__":
    run()
