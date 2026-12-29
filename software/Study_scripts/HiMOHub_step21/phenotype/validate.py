"""Test transport of continuous baseline scores at all matched sites."""

from clinical import *
from scipy.special import expit


def join(t, w):
    u = t[t.week == 0].merge(
        t[t.week == w][["who", "site", "active"]],
        on=["who", "site"],
        suffixes=["", "_later"],
        validate="1:1",
    )
    u["ileal"] = u.site.str.lower().str.contains("ileum").astype(float)
    u["const"] = 1.0
    return u


def design(t, cols):
    return t[["const"] + cols].astype(float)


def pred(t, cols):
    x = design(t, cols)
    w = 1 / t.groupby("who").who.transform("size")
    r = sm.GLM(t.active_later.astype(float), x, family=sm.families.Binomial(), freq_weights=w).fit()
    assert r.converged
    return expit(design(test, cols).values @ r.params.values), r.params


if __name__ == "__main__":
    dev, ext = pd.read_pickle(Q / "transfer.pkl")
    test = join(ext, 1)
    i = pd.factorize(test.who)[0]
    N = max(i) + 1
    b = np.random.default_rng(973).multinomial(N, np.ones(N) / N, 25000)
    s = np.vstack([np.ones(N), b])[:, i]
    y = test.active_later.values.astype(int)
    P = s[:, y == 1]
    N0 = s[:, y == 0]
    den = P.sum(1) * N0.sum(1)
    ok = den > 0

    def metrics(p):
        delta = p[y == 1, None] - p[y == 0]
        auc = ((P @ ((delta > 0) + 0.5 * (delta == 0))) * N0).sum(1)[ok] / den[ok]
        return dict(AUROC=auc, Brier=s @ ((p - y) ** 2) / s.sum(1))

    rows = []
    coef = []
    for w in [6, 22]:
        d0 = join(dev, w)
        for base in [["active", "ileal"], ["active", "ileal", "Intensity", "Balance"]]:
            for plus in [["Vascular stress"], PC, ["IL4I1 / IDO1"], ["Intensity", "Balance"]]:
                if plus[0] in base:
                    continue
                name = " + ".join(base)
                extname = " + ".join(plus)
                r1, t1 = pred(d0, base)
                r2, t2 = pred(d0, base + plus)
                for fitted, lab in [(t1, "Base"), (t2, "Extended")]:
                    for term, val in fitted.items():
                        coef.append([w, name, extname, lab, term, val])
                for metric, a in metrics(r1).items():
                    e = metrics(r2)[metric]
                    diff = (e - a) * (1 if metric == "AUROC" else -1)
                    rows.append(
                        [
                            w,
                            len(d0),
                            d0.who.nunique(),
                            name,
                            extname,
                            len(test),
                            N,
                            y.sum(),
                            metric,
                            a[0],
                            e[0],
                            diff[0],
                            *np.quantile(diff[1:], [0.025, 0.975]),
                            len(diff) - 1,
                        ]
                    )
    ds = out(
        pd.DataFrame(
            rows,
            columns="week train_sites train_people benchmark added test_sites people involved metric base extended gain lo hi valid".split(),
        ),
        "Axis_transfer",
    )
    out(
        pd.DataFrame(coef, columns="week benchmark added model term coefficient".split()),
        "Axis_coefficients",
    )
    print(ds[ds.added == "Vascular stress"].round(4).to_string(index=False))
