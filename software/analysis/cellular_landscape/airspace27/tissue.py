from common import *
import statsmodels.api as sm


def model(z, kind, outcome, partner, adjust):
    controls = ["study"] if kind == "Skin" else ["region", "dx"]
    cov = [] if kind == "Skin" else ["ind", "prior"]
    if adjust:
        cov += ["KRT" if kind == "Skin" else "Injury"]
    x = z[[partner, outcome]].copy()
    x = (x - x.mean()) / x.std()
    assert np.isfinite(x).all().all()
    X = np.ones((len(x), 1))
    for c in [
        *[z[k].values for k in cov],
        *[v for k in controls for v in pd.get_dummies(z[k], dtype=float).to_numpy().T],
    ]:
        Y = np.column_stack([X, c])
        if np.linalg.matrix_rank(Y) > X.shape[1]:
            X = Y
    X = np.c_[X, x[partner].values]
    assert np.linalg.matrix_rank(X) == X.shape[1]
    if kind == "Skin":
        p = sm.OLS(x[outcome].values, X).fit(cov_type="HC3", use_t=True)
    else:
        p = sm.WLS(
            x[outcome].values, X, weights=1 / z.groupby("pid").pid.transform("size").values
        ).fit(cov_type="cluster", cov_kwds={"groups": z.pid.values}, use_t=True)
    lo, hi = p.conf_int()[-1]
    return dict(beta=p.params[-1], lo=lo, hi=hi, p=p.pvalues[-1])


def prepare():
    skin = pd.read_pickle(W / "epith26/private/pairs.pkl")[-1]
    allskin = []
    for (k, arm), v in skin.items():
        for endpoint, a in v.items():
            if endpoint not in ["Follow-up", "Baseline", "Week 52"]:
                continue
            x = pd.DataFrame(
                {
                    name: panel(a, genes)
                    for name, genes in (M | E).items()
                    if name not in ["IgG", "Gland"]
                }
            )
            x["KRT"] = a["Reactive keratins"]
            x["Defense"] = a["Epidermal defense"]
            allskin.append(x.assign(study="GSE" + k, arm=arm, endpoint=endpoint, pid=x.index))
    skin = pd.concat(allskin, ignore_index=True)
    gut = pd.read_pickle(W / "history25/private/joint.pkl")[0]
    b = pd.read_pickle(W / "core26/private/bowel.pkl")
    t = gut[gut.visit.eq("Index")].copy()
    f = pd.DataFrame(
        {
            name: panel(t, genes)
            for name, genes in (M | E).items()
            if name not in ["Skin KRT", "Keratinocytes"]
        }
    )
    f["pid"] = t.pid
    f["site"] = t.site
    f["Injury"] = panel(t, "DUOX2 DUOXA2 REG1A REG1B")
    f["Gland"] = t["Gland repair"]
    b = b[["pid", "site", "prior", "resolved", "region", "dx", "study", "ind", "history"]]
    f = f.merge(b, on=["pid", "site"], validate="1:1")
    pd.to_pickle((skin, f), Q / "tissue.pkl")
    return skin, f


def calc():
    s, g = prepare()
    out = []
    for kind, src, pair, targets in [
        (
            "Skin",
            s,
            [
                ("Active", "Follow-up"),
                ("Active", "Baseline"),
                ("Placebo", "Follow-up"),
                ("Long", "Week 52"),
            ],
            ["Defense", "S100 pair", "Other defense"],
        ),
        (
            "Gut",
            g,
            [
                ("Inactive", "Index"),
                ("Resolved", "Index"),
                ("Inactive twice", "Index"),
                ("Persistent", "Index"),
            ],
            ["Gland", "Defense", "S100 pair", "Other defense"],
        ),
    ]:
        for arm, ep in pair:
            if kind == "Skin":
                v = s[(s.arm == arm) & (s.endpoint == ep)]
            else:
                v = g[g.resolved == 1.0] if arm == "Inactive" else g[g.history == arm]
            assert len(v) > 0, arm
            for study, a in [("All", v), *v.groupby("study")]:
                if a.pid.nunique() < 8 or (
                    study != "All"
                    and ((arm, ep) not in [("Active", "Follow-up"), ("Inactive", "Index")])
                ):
                    continue
                assert a.pid.nunique() == len(a) or kind == "Gut"
                for adjust in [False, True]:
                    for name in targets:
                        for partner in keys:
                            if partner not in a:
                                continue
                            out.append(
                                dict(
                                    tissue=kind,
                                    study=study,
                                    arm=arm,
                                    visit=ep,
                                    model="Adjusted" if adjust else "Basic",
                                    center=name,
                                    partner=partner,
                                    units=a.pid.nunique(),
                                    sites=len(a),
                                    **model(a, kind, name, partner, adjust),
                                )
                            )
    x = write(out, "tissue", ["tissue", "study", "arm", "visit", "model", "center"])
    print(
        x.query(
            "arm in ['Active','Inactive','Resolved'] and visit!='Baseline' and model=='Basic' and study=='All' and center in ['Gland','Defense']"
        )
        .sort_values("p")
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    calc()
