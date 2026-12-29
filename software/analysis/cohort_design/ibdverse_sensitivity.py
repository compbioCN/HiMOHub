"""Follow-up checks by accession and depth. Rebuild donor scores without exporting IDs."""

import numpy as np
import pandas as pd
from ibdverse_program import full, labels, pairs, ok, here

rng = np.random.default_rng(92853)


def estimate(x, y, c):
    b = np.linalg.lstsq(c, np.column_stack([x, y]), rcond=None)[0]
    u, v = (np.column_stack([x, y]) - c @ b).T
    return u @ v / (u @ u)


def test(which):
    data = ok[(ok.lineage == "MonoMac") & ok.donor.isin(which)]
    sites = data.pivot(index="donor", columns="tissue", values=["size", "sum", "score"])
    d = sites.score.ileum - sites.score.blood
    a = pairs.loc[d.index]
    strata = (a.ileum + "|" + a.blood).astype("category").cat.codes
    s = labels.loc[d.index].eq("inflamed").to_numpy(float)
    X = np.column_stack([np.ones(len(a)), pd.get_dummies(strata, drop_first=True, dtype=float)])
    z = np.column_stack([X, np.log2(sites["size"]), np.log2(sites["sum"])])
    assert np.isfinite(z).all()
    print(pd.crosstab(strata, s))
    for method, c in [("source", X), ("source_and_depth", z)]:
        y = d.to_numpy()
        b = estimate(s, y, c)
        bs = np.array(
            [estimate(s[i], y[i], c[i]) for i in rng.integers(0, len(y), size=(3000, len(y)))]
        )
        assert np.isfinite(bs).all()
        yield [
            len(y),
            int(s.sum()),
            int(len(y) - s.sum()),
            method,
            b,
            *np.quantile(bs, [0.025, 0.975]),
        ]


out = []
for name, persons in [
    ("all", full.index),
    ("same_accession", full.index.intersection(pairs[pairs.blood == pairs.ileum].index)),
]:
    for row in test(persons):
        out.append([name] + row)
r = pd.DataFrame(
    out,
    columns=[
        "cohort",
        "donors",
        "inflamed",
        "uninflamed",
        "adjustment",
        "adjusted_mean_difference",
        "lower95",
        "upper95",
    ],
)
print(r.to_string(index=False))
r.to_csv(here / "ibdverse_sensitivity.tsv", sep="\t", index=False)
