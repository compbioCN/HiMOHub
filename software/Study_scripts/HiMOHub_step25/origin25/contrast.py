"""Compare patient-weighted paired changes across two intestinal histories."""

from joint import *
import statsmodels.api as sm

files = pd.read_pickle(Q / "joint.pkl")
obs, d = pd.read_pickle(W / "core24/private/link.pkl")
compare = []


def model(a, b):
    parts = []
    for state in ["IN", "II"]:
        y = files["IBD " + state]
        f = 100 * y[b] / (y[a] + y[b])
        data = d[d.history == state].set_index(["donor", "site"])[["diagnosis"]].copy()
        assert data.index.is_unique and set(data.index) == set(f.loc[0].index)
        data["base"] = f.loc[0]
        data["delta"] = f.loc[1] - data.base
        data["arm"] = int(state == "IN")
        parts.append(data)
    u = pd.concat(parts).dropna().reset_index()
    if u.groupby("arm").donor.nunique().min() < 6:
        return
    h = pd.get_dummies(u[["site", "diagnosis"]], drop_first=True, dtype=float)
    h["arm"] = u.arm
    h["base"] = u.base
    h = sm.add_constant(h, has_constant="add")
    if np.linalg.matrix_rank(h) < h.shape[1]:
        return
    w = 1 / u.groupby(["donor", "arm"]).site.transform("size")
    fit = sm.WLS(u.delta, h, weights=w).fit(
        cov_type="cluster", cov_kwds={"groups": u.donor}, use_t=True
    )
    compare.append(
        [
            "GSE282122",
            a,
            b,
            len(u),
            u.donor.nunique(),
            u[u.arm == 1].donor.nunique(),
            u[u.arm == 0].donor.nunique(),
            fit.params.arm,
            *fit.conf_int().loc["arm"],
            fit.pvalues.arm,
        ]
    )


if __name__ == "__main__":
    for a, b in combinations(panels, 2):
        model(a, b)
    v = pd.DataFrame(compare, columns="accession A B sites people n_IN n_II beta lo hi p".split())
    write("contrast", adjust(v, ["accession"]))
    print(v[(v.A == "C1q") & (v.B == "Matrix synthesis")].to_string(index=False))
    print(v.nsmallest(8, "p").to_string(index=False))
    # Same-direction intersection-union test across two distinct sources.
    t = pd.read_table(O / "Origin25_balance.tsv")
    g = t[t.contrast == "IBD IN"].merge(
        t[t.contrast == "PsO week 28"], on=["A", "B"], suffixes=("_gut", "_skin"), validate="1:1"
    )
    assert len(g) == 55
    g = g[
        ["A", "B"]
        + [f"{c}_{k}" for k in ["gut", "skin"] for c in ["accession", "beta", "lo", "hi", "p"]]
    ]
    g["p"] = np.where(g.beta_gut * g.beta_skin > 0, np.maximum(g.p_gut, g.p_skin), 1)
    assert np.isfinite(g.p).all()
    g["q"] = st.false_discovery_control(g.p)
    write("joint", g.sort_values("q"))
