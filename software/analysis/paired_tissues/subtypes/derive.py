from model import *
from scipy.spatial.distance import cdist


def normalize(z):
    return scale(score(scale(z), {k: panels[k] for k in features}))


def scalar(a):
    return st.zscore(a, axis=0, ddof=1)


def fit_rna(d, keys, U, V):
    # Equal-weight source sampling. Fit aggregate RNA to the standardized first canonical variate.
    A = np.zeros((len(features), len(features)))
    B = np.zeros((len(features), 2))
    for k in keys:
        x, y, z, v = d[k]
        W = normalize(z).values
        t = scalar(np.c_[x @ U, y @ V])
        A += W.T @ W / (len(x) - 1)
        B += W.T @ t / (len(x) - 1)
    return np.linalg.solve(A + len(keys) * np.eye(len(A)), B)


def work():
    d = matrix()
    Us, s, Vs, C, vals = training(d)
    U, V = Us[0], Vs[0]
    t = save(
        [
            dict(
                rank=j + 1,
                value=v,
                null95=np.quantile(vals[:, j], 0.95),
                p=(1 + (vals[:, j] >= v).sum()) / 5000,
            )
            for j, v in enumerate(s)
        ],
        "spectrum",
        True,
    )
    print(t)
    rna = fit_rna(d, C, U, V)
    save(
        [
            dict(
                feature=k,
                genes="|".join(panels[k]),
                cell_class="T" if k in tc else "Monocyte and macrophage",
                subsets="|".join("T.%02d" % j for j in tc.get(k, [])),
                loading=w,
                rna_T=rna[j, 0],
                rna_M=rna[j, 1],
            )
            for j, (k, w) in enumerate(zip(features, np.r_[U, V]))
        ],
        "weights",
    )
    save(
        pd.DataFrame(np.mean(list(C.values()), 0), index=groups, columns=list(mo))
        .rename_axis("T")
        .reset_index(),
        "covariance",
    )
    rows = []
    points = []
    gauss = []
    ablation = []
    adj = []
    for k, (x, y, z, b) in d.items():
        active = [q for q in C if q != k and not (k.startswith("RA") and q.startswith("RA"))]
        u, _, v = decompose(np.mean([C[t] for t in active], axis=0))
        u = u[0]
        v = v[0]
        s1 = (U @ u + V @ v) / 2
        w = fit_rna(d, active, u, v)
        rna2 = scalar(normalize(z).values @ w)
        xt = scalar(x @ u)
        ym = scalar(y @ v)
        joint = scalar(xt + ym)
        rna1 = scalar(rna2.sum(1))
        for name, g, h in [
            ("Coupling", xt, ym),
            ("RNA to joint", joint, rna1),
            ("RNA to T", xt, rna2[:, 0]),
            ("RNA to myeloid", ym, rna2[:, 1]),
            ("IFN only", joint, normalize(z).IFN),
        ]:
            rows.append(
                dict(
                    cohort=k,
                    model="Test" if k in hold else "Leave disease out",
                    test=name,
                    alignment=s1,
                    **(partial(g, h) if name == "Coupling" else pair(g, h)),
                )
            )
        # exclude IFN-high T and recalculate composition over remaining subsets
        a = np.log2(b[groups[:-1]] + 0.5)
        a = a.sub(a.mean(1), axis=0)
        sub = standard(b, a) @ u[:-1]
        sub = scalar(sub)
        ablation.append(dict(cohort=k, **partial(sub, ym)))
        if k in ["CD", "SLE"]:
            f = sm.OLS(xt, sm.add_constant(ym)).fit(cov_type="HC3", use_t=True)
            med = sm.OLS(
                xt, sm.add_constant(np.c_[ym, np.log(b["T"]), np.log(b.MonoMacDepth / b.M)])
            ).fit(cov_type="HC3", use_t=True)
            for mod, r in [("Simple", f), ("Depth", med)]:
                adj.append(
                    dict(
                        cohort=k,
                        model=mod,
                        beta=r.params[1],
                        lo=r.conf_int()[1, 0],
                        hi=r.conf_int()[1, 1],
                        p=r.pvalues[1],
                    )
                )
        points.append(
            pd.DataFrame(
                dict(
                    cohort=k,
                    T=xt,
                    Myeloid=ym,
                    Joint=joint,
                    proxy=rna1,
                    IFN=normalize(z).IFN.to_numpy(),
                    minus=sub,
                    group=b.group.values,
                    ifn_cells=100 * b["IFN-high"].values / b["T"].values,
                )
            )
        )
    points = pd.concat(points, ignore_index=True)
    points.to_pickle("points.pkl")
    for k in ["Discovery", "SLE", "CD"]:
        X = points.loc[
            ~points.cohort.isin(hold) if k == "Discovery" else points.cohort.eq(k), ["T", "Myeloid"]
        ].values
        for n in range(1, 5):
            g = GaussianMixture(n, n_init=30, random_state=3251, reg_covar=0.0001).fit(X)
            pred = g.predict(X)
            count = np.bincount(pred)
            gauss.append(dict(scope=k, components=n, BIC=g.bic(X), minimum=count.min(), n=len(X)))
    w = save(rows, "replication")
    w["q"] = w.groupby(["test", "model"]).p.transform(st.false_discovery_control)
    save(w, "replication")
    print(w.pivot(index="cohort", columns="test", values="rho").round(3))
    print(save(ablation, "ablation", True).round(4))
    print(save(gauss, "mixture").round(2))
    save(adj, "depth")
    print("RNA weights", np.round(rna.T, 2))


if __name__ == "__main__":
    work()
