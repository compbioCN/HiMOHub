"""Paired and cross-history decompositions of per-cell immunoglobulin heavy chain abundance."""

from stats23 import *

m, sets, n, parts = load("282122")
p = pair(m)
d0, d1 = extract(p, parts)
rows = []
detail = {}
residual = []
for k in ["IgG", "IgA"]:
    f = k + " Dominant fraction"
    u = k + " Dominant mean"
    v = k + " Other mean"
    cols = [k + " Dominant count", k + " Other count"]
    h = p[
        (d0[cols].min(axis=1) >= 5)
        & (d1[cols].min(axis=1) >= 5)
        & (d1[cols].sum(axis=1) >= 20)
        & (d0[cols].sum(axis=1) >= 20)
    ]
    b = d0.loc[h.index]
    t = d1.loc[h.index]
    c = (t[f] - b[f]) * (t[u] + b[u] - t[v] - b[v]) / 2
    s = (t[f] + b[f]) * (t[u] - b[u]) / 2 + (1 - (t[f] + b[f]) / 2) * (t[v] - b[v])
    pre, post = extract(p, sets["CP10K"])
    y = post["Plasma / " + k] - pre["Plasma / " + k]
    np.testing.assert_allclose(c + s, y.loc[h.index])
    z = h.assign(Fraction=c, Expression=s, Total=y.loc[h.index])
    detail[k] = z
    for arm, group in z.groupby("history"):
        v0 = group.groupby("donor")[["Fraction", "Expression", "Total"]].mean()
        if len(v0) < 6:
            continue
        for label in v0:
            rows.append([arm, k, label, len(group), len(v0), *test(v0[label])])
    # Decompose post-treatment values into a contribution from dominant-cell fraction at a common RNA concentration, and deviations from that concentration.
    # Each person has equal weight when estimating common RNA means. Stage-specific means below require at least one cell of the subtype.
    idx = p[p.history.isin(["IN", "NN"]) & post["Plasma / " + k].notna()]
    z = parts.reindex(idx.key_end).set_axis(idx.index)
    assert z[f].notna().all()

    def estimator(w):
        n = z[f]
        D = z[u].fillna(0)
        O = z[v].fillna(0)
        m1 = np.average(D, weights=n * w)
        m0 = np.average(O, weights=(1 - n) * w)
        cp = n * m1 + (1 - n) * m0
        y = n * D + (1 - n) * O
        np.testing.assert_allclose(y, post.loc[idx.index, "Plasma / " + k])
        return pd.DataFrame({"Fraction": cp, "Expression": y - cp, "Total": y})

    baseline = estimator(1.0 / idx.groupby("donor").site.transform("size"))
    leave = []
    for who0 in idx.donor.unique():
        t0 = idx[idx.donor != who0]
        w0 = 1 / t0.groupby("donor").site.transform("size")
        u0 = estimator(w0.reindex(idx.index, fill_value=0)).loc[t0.index]
        leave.append({a: reg(t0, u0[a])[0] for a in baseline})
    L = pd.DataFrame(leave)
    assert L.notna().all().all()
    se = np.sqrt((len(L) - 1) / len(L) * ((L - L.mean()) ** 2).sum())
    for value in baseline:
        beta = reg(idx, baseline[value])[0]
        lo, hi = stats.t.interval(0.95, len(L) - 1, loc=beta, scale=se[value])
        pv = 2 * stats.t.sf(abs(beta) / se[value], len(L) - 1)
        residual.append([k, value, len(idx), idx.donor.nunique(), beta, lo, hi, pv])
pd.to_pickle(detail, Q / "partition.pkl")
print(
    frame(rows, "history class component pairs people beta lo hi p", ["history"], "partition")
    .round(4)
    .to_string(index=False)
)
print(
    frame(residual, "class component pairs people beta lo hi p", lambda i: "all", "residual")
    .round(4)
    .to_string(index=False)
)
