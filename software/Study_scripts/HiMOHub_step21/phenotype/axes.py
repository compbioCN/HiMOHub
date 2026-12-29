from learn import *
from sklearn.mixture import GaussianMixture

PC = ["Immune matrix", "Vascular stress", "Epithelial vs stromal"]
sfix = np.array([1, -1, 1])
W0 = VV[:, :3] * sfix


def transform(x, split=False, raw=False):
    a = x[f].fillna(0).to_numpy() @ W0
    t = pd.DataFrame(a, columns=PC, index=x.index)
    if not raw:
        t = z(t)
    return t.join(x[["Intensity", "Balance", "M", "T", "E", "F"]])


def stable():
    leave = []
    for typ in ["source", "disease"]:
        for n, s in train.groupby(typ):
            keep = ~train.groupby("source")[typ].first().isin([n])
            assert (~keep).sum() >= 1
            _, v = eigen(C[keep])
            cv = np.abs((v * VV).sum(0))
            for j, a in enumerate(cv[:8]):
                leave.append([typ, n, j + 1, a])
    t = out(pd.DataFrame(leave, columns=["group", "omitted", "rank", "cosine"]), "Omission")
    r = np.random.default_rng(213)
    arr = []
    for i in range(300):
        # Independent gene program permutations across patients in the same study.
        mats = []
        for x in cache:
            y = r.permuted(x, axis=0)
            mats.append(y.T @ y / len(y))
        arr.append(eigen(np.array(mats))[0])
    m = np.array(arr)
    a = out(
        pd.DataFrame(
            dict(
                rank=np.arange(8) + 1,
                variance=l[:8],
                null95=np.percentile(m[:, :8], 95, axis=0),
                min_source=t.query('group=="source"').groupby("rank").cosine.min().values,
                min_disease=t.query('group=="disease"').groupby("rank").cosine.min().values,
            )
        ),
        "Dimensions",
    )
    print(a.to_string(index=False), flush=True)
    assert all(a.iloc[:3].min_source > 0.95)


def profiles():
    load = pd.DataFrame(W0, columns=PC, index=f)
    load.index.name = "short"
    evinfo.join(load).reset_index().to_csv(O / "Loadings.tsv", sep="\t", index=False)
    rows = []
    Z = []
    for n, x in d.groupby("source"):
        t = transform(x)
        t["project"] = x.project
        t["source"] = n
        t["stage"] = "Clinical" if n not in set(train.source) else "Learning"
        Z.append(t)
        for pc in PC:
            for k in ["Intensity", "Balance", "M", "T", "F", "E"]:
                r = st.pearsonr(t[pc], t[k])
                rows.append(
                    [x.project.iat[0], t.stage.iat[0], len(x), pc, k, r.statistic, r.pvalue]
                )
    data = pd.DataFrame(rows, columns="study stage n dimension marker r p".split())
    data["q"] = st.false_discovery_control(data.p)
    out(data, "Axis_correlations")
    sm = []
    for (a, b), h in data.groupby(["dimension", "marker"]):
        for scope, t in [
            ("Learning", h[h.stage == "Learning"]),
            ("Clinical", h[h.stage == "Clinical"]),
        ]:
            p = np.arctanh(t.r)
            r = st.ttest_1samp(p, 0)
            ci = r.confidence_interval()
            sm.append([scope, a, b, len(t), *np.tanh([p.mean(), *ci]), r.pvalue])
    h = pd.DataFrame(sm, columns="stage dimension marker studies r lo hi p".split())
    h["q"] = st.false_discovery_control(h.p)
    out(h, "Axis_correlations_pooled")
    zt = pd.concat(Z).sort_index()
    zt.to_pickle(Q / "scores.pkl")
    return zt


def compare(t):
    # Compare 1-4 full covariance mixture models on a single standardized basis.
    # Keep every learning observation once, then average predictive density by held-out source.
    tr = t[t.stage == "Learning"][PC].to_numpy()
    rows = []
    models = []
    for k in range(1, 5):
        m = GaussianMixture(
            n_components=k, covariance_type="full", n_init=30, random_state=353, max_iter=400
        ).fit(tr)
        assert m.converged_
        models.append(m)
        for name, v in t[t.stage == "Clinical"].groupby("project"):
            rows.append([k, name, len(v), m.bic(tr), m.score(v[PC].values)])
    h = pd.DataFrame(rows, columns="groups study n BIC log_density".split())
    h["gain"] = h.log_density - h.study.map(h[h.groups == 1].set_index("study").log_density)
    out(h, "Density")
    print(h.groupby("groups").agg({"gain": ["mean", "min", "max"], "BIC": "mean"}))
    summary = []
    for k, u in h[h.groups > 1].groupby("groups"):
        r = st.ttest_1samp(u.gain, 0)
        a, b = r.confidence_interval()
        summary.append([k, len(u), u.gain.mean(), a, b, r.pvalue])
    s = pd.DataFrame(summary, columns="groups sources gain lo hi p".split())
    s["q"] = st.false_discovery_control(s.p)
    out(s, "Density_gain")


if __name__ == "__main__":
    cache = [t[f].fillna(0).to_numpy() for _, t in train.groupby("source")]
    stable()
    compare(profiles())
