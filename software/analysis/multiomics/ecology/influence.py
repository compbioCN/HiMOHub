"""Check uncertainty in the two selected paired contrasts."""

from lineage import *


def one(a, k):
    X = design([a])
    ix = a.rid.values
    anchor = score(tuple(G["PF001"]))[0][ix]
    v = score(members[k] if k in members else (k,))[0][ix]

    def val(mask):
        U = residual(X[mask], np.c_[anchor, v][mask])
        return U[:, 0] @ U[:, 1]

    return np.array([val(np.arange(len(a)) != i) for i in range(len(a))])


def main():
    df = read("matched_lineages.tsv")
    out = []
    for (lin, k), f in df.groupby(["lin", "target"]):
        weights = []
        deltas = []
        rows = []
        for key, (a, b) in frameiter([lin, "Epithelial"]):
            g = f[(f.project == key["project"]) & (f.tissue == key["tissue"])]
            if not len(g):
                continue
            v = one(b, k) - one(a, k)
            w = (len(v) - 1) * np.var(v)
            weights.append(1 / w)
            deltas.append(-g.delta.item())
            rows.append(dict(**key, var=w, target=k))
        x = np.array(deltas)
        w = np.array(weights)
        m = len(x)
        mu = np.average(x, weights=w)
        q = np.sum(w * (x - mu) ** 2)
        tau = max(0, (q - m + 1) / (w.sum() - sum(w * w) / w.sum()))
        weight = 1 / (1 / w + tau)
        e = np.average(x, weights=weight)
        se = np.sqrt(max(1, sum(weight * (x - e) ** 2) / (m - 1)) / weight.sum())
        lo, hi = e + np.array([-1, 1]) * st.t.ppf(0.975, m - 1) * se
        out.append(
            dict(
                target=k,
                lineage=lin,
                sources=m,
                delta=e,
                lo=lo,
                hi=hi,
                p=2 * st.t.sf(abs(e) / se, m - 1),
                sign_p=st.binomtest(sum(x > 0), m).pvalue,
            )
        )
    a = pd.DataFrame(out)
    print(a.to_string(index=False))
    save(a, "lineage_jackknife")


if __name__ == "__main__":
    main()
