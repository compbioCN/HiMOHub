"""Test whether declines co-occur in the same people more often than indicated by their separate frequencies."""

from pathlib import Path
from itertools import combinations
from scipy import stats
import numpy as np
import os

os.chdir(Path(__file__).resolve().parents[1])
import pandas as p

d = {k: y for c, k, y in p.read_pickle("cells23/private/matched.pkl") if c == "282122"}
u = p.read_pickle("cells23/private/partition.pkl")
t = d["CCR6 T"]
m = d["C1Q macrophages"]
f = d["WNT2B fibroblasts"]
for frame in [m, f, u["IgG"]]:
    assert frame.key.equals(t.loc[frame.index].key)
x = t[["history", "donor", "site", "T17", "Gap"]].assign(
    CXCL=m.Chemokine,
    MG=m.Complement - m.Chemokine,
    Inflam=f.Inflammatory,
    FG=f.Niche - f.Inflammatory,
    IgG=u["IgG"].Total,
)

x.to_pickle("cells23/private/joint.pkl")


def null(n, margins):
    # Independent random allocation of each column's observed number of declines.
    vals = np.arange(n + 1)
    pr = (vals == n).astype(float)
    for nplus in margins:
        pr = pr @ stats.hypergeom.pmf(vals[None, :], n, vals[:, None], nplus)
    np.testing.assert_allclose(pr.sum(), 1)
    return pr


axes = ["T17", "CXCL", "Inflam", "IgG"]
out = []
for h in ["IN", "II", "NN"]:
    for ids in [*combinations(axes, 2), *combinations(axes, 3), axes, ["Gap", "MG", "FG"]]:
        ids = list(ids)
        a = x.dropna(subset=ids).query("history==@h")
        b = a.groupby("donor")[ids].mean()
        n = len(b)
        if n < 6:
            continue
        yes = b.gt(0) if "Gap" in ids else b.lt(0)
        c = yes.sum().astype(int).tolist()
        obs = int(yes.all(axis=1).sum())
        prob = null(n, c)
        est = stats.binomtest(obs, n).proportion_ci()
        out.append(
            [
                h,
                " + ".join(ids),
                len(a),
                n,
                "|".join(map(str, c)),
                obs,
                obs / n,
                est.low,
                est.high,
                prob @ np.arange(n + 1),
                prob[obs:].sum(),
            ]
        )
a = p.DataFrame(
    out,
    columns="history programs segments people margins simultaneous fraction lo hi expected p".split(),
)
a["p"] = a.p.clip(0, 1)
a["q"] = stats.false_discovery_control(a.p)
a.to_csv("cells23/public/Cell23_joint.tsv", sep="\t", index=False, float_format="%.10g")
print(a[(a.history == "IN") | (a.q < 0.05)].round(3).to_string(index=False))
