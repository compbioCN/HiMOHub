from follow import *
from scipy.special import expit
from sklearn.metrics import roc_auc_score


def partial(d, y, x, adj):
    X = sm.add_constant(d[adj]).to_numpy()
    assert np.linalg.matrix_rank(X) == X.shape[1]
    return d[x].values - X @ np.linalg.lstsq(X, d[x], rcond=None)[0], d[
        y
    ].values - X @ np.linalg.lstsq(X, d[y], rcond=None)[0]


def run():
    ext = pd.read_pickle(Q / "external.pkl")
    d = pd.read_pickle(Q / "discovery.pkl")
    ext = {"E-MTAB-14509": d, **ext}
    tests = []
    head = []
    scores = {}
    rng = np.random.default_rng(22994)
    for name, t in ext.items():
        w = 4 if name == "GSE178228" else 12
        cov = ["arm", "dose"] if name == "GSE117239" else [] if name == "GSE178228" else ["arm"]
        t = t.copy()
        t["dEnd"] = t.Four - t.Four0
        for key in disjoint + (["PASI"] if name != "GSE201827" else []):
            adj = cov + [key + "0", "Four0"]
            s = t.dropna(
                subset=adj + [key, "dEnd"] + (["d1"] if name != "GSE201827" else [])
            ).copy()
            # Matched samples, same covariates and residual common scale within each setting.
            adj0 = adj
            for mode, features in [("End", ["dEnd"])] + ([("Week1", ["d1"])] if "d1" in s else []):
                x, y = partial(s, key, features[0], adj0)
                r = np.corrcoef(x, y)[0, 1]
                df = len(s) - len(adj0) - 2
                lo, hi = np.tanh(np.arctanh(r) + np.array([-1, 1]) * 1.96 / np.sqrt(df - 1))
                tests.append(
                    dict(
                        cohort=name,
                        week=w,
                        endpoint=key,
                        predictor=mode,
                        n=len(s),
                        r=r,
                        lo=lo,
                        hi=hi,
                        p=2 * st.t.sf(abs(r) * np.sqrt(df / (1 - r * r)), df),
                    )
                )
                scores[name, key, mode] = pd.DataFrame(dict(x=x, y=y, arm=s.arm.values))
            if "d1" in s:
                m = s.assign(dEnd=z(s.dEnd), d1=z(s.d1))
                m[key] = z(m[key])
                r = calc(m, key, ["dEnd", "d1"], adj0, [1, -1])
                y0 = loo(m, key, adj0 + ["d1"])
                y1 = loo(m, key, adj0 + ["dEnd"])
                head.append(
                    dict(
                        cohort=name,
                        week=w,
                        endpoint=key,
                        MAE_early=abs(y0).mean(),
                        MAE_late=abs(y1).mean(),
                        **r,
                    )
                )
    tests = export(adjust(tests, ["predictor"]), "tracking")
    head = pd.DataFrame(head)
    head["q"] = st.false_discovery_control(head.p)
    print(tests.round(4).to_string(index=False))
    print(export(head, "timing").round(4).to_string(index=False))
    pd.to_pickle(scores, Q / "residuals.pkl")
    # Look for a long-term association in the secukinumab arm
    t = ext["GSE201827"]
    s = t[t.arm == 1].dropna(subset=["Four52", "Four"]).copy()
    print("W12 + W52 n =", len(s))
    summ = []
    for key in disjoint:
        for mode, k, C in [
            ("Early", "Four", [key + "0", "Four0"]),
            ("Beyond week 12", "Four", [key + "0", key, "Four0"]),
            ("Concurrent", "Four52", [key + "0", key, "Four0", "Four"]),
        ]:
            u, r = partial(s, key + "52", k, C)
            n = len(s)
            df = n - len(C) - 2
            cor = np.corrcoef(u, r)[0, 1]
            lo, hi = np.tanh(np.arctanh(cor) + np.array([-1, 1]) * 1.96 / np.sqrt(df - 1))
            summ.append(
                dict(
                    cohort="GSE201827",
                    arm="Secukinumab",
                    week=52,
                    n=n,
                    endpoint=key,
                    model=mode,
                    r=cor,
                    lo=lo,
                    hi=hi,
                    p=2 * st.t.sf(abs(cor) * np.sqrt(df / (1 - cor * cor)), df),
                )
            )
    v = pd.DataFrame(summ)
    v["q"] = st.false_discovery_control(v.p)
    print(export(v, "late").round(3).to_string(index=False))


if __name__ == "__main__":
    run()
