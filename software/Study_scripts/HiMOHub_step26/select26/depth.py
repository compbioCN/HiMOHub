"""Downsample raw pseudobulks to equal RNA depth within each site and bootstrap people."""

from paired import *


def run():
    sys.path.insert(0, str(W / "states24"))
    from states24.test import pseudobulk

    x, m, _ = pseudobulk("282122")
    d, a, b, u, v = pd.read_pickle(Q / "paired.pkl")
    data = []
    for name, idx in [
        ("CA4", ["Endothelial.02"]),
        ("Venous", ["Endothelial.04", "Endothelial.09", "Endothelial.20"]),
    ]:
        s = x[x.cluster.isin(idx)].groupby("visit")[markers + ["depth"]].sum()
        for suffix, z in [("", a), ("_end", b)]:
            sub = s.loc[d["visit" + suffix]]
            np.testing.assert_array_equal(sub.depth, z[name + " depth"])
            data.append(sub.values.astype("int64"))
    y = np.stack(data, axis=0)
    targets = y[:, :, -1].min(0)
    assert targets.min() > 0
    res = np.empty((1000, len(u), 2))
    code = pd.factorize(d.donor, sort=True)[0]
    weights = np.eye(len(u))[code]
    weights /= weights.sum(0)
    # Sequential hypergeometric draws generate exact multivariate hypergeometric samples.
    for i, t in enumerate(y):
        score = 0
        remain = t[:, -1].copy()
        budget = np.broadcast_to(targets, (len(res), len(targets))).copy()
        for m in range(4):
            val = RNG.hypergeometric(t[:, m], remain - t[:, m], budget)
            score += np.log2(1 + val / targets * 1e6) / 4
            remain -= t[:, m]
            budget -= val
        if i % 2:
            res[:, :, i // 2] += score @ weights
        else:
            res[:, :, i // 2] = -(score @ weights)
    X = np.concatenate(
        [res, np.broadcast_to((v - u)[["IgG", "IL1B"]].values, (len(res), len(u), 2))], axis=2
    )
    si = samples(len(u))
    j = RNG.integers(len(res), size=(len(si), 1))
    f = norm(X[j, si])
    y = f[:, :, 2:].transpose(0, 2, 1) @ f[:, :, :2]
    e = norm(X)
    y[0] = (e[:, :, 2:].transpose(0, 2, 1) @ e[:, :, :2]).mean(axis=0)
    w, x, t, z = y.reshape(len(si), 4).T
    mat = np.stack([w, x, t, z, w - x, z - t, w - x + z - t], axis=1)
    out = []
    for row in results(mat, axes):
        out.append(
            dict(
                study="GSE282122",
                program="Adhesion",
                people=len(u),
                sites=len(d),
                min_UMI=targets.min(),
                median_UMI=np.median(targets),
                **row,
            )
        )
    pd.to_pickle(res, Q / "thinned.pkl")
    print(write("depth", out, ["program"]).round(4).to_string(index=False))


if __name__ == "__main__":
    run()
