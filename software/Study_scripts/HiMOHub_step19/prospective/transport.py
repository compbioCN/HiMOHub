from follow import *
from sklearn.metrics import roc_auc_score


def test():
    ext = pd.read_pickle(Q / "external.pkl")
    d = pd.read_pickle(Q / "discovery.pkl")
    lock = read(PUB / "locked.tsv")
    ext = {"E-MTAB-14509": d, **ext}
    rows = []
    perf = []
    pred = {}
    rng = np.random.default_rng(43930)
    hard = []
    for name, t in ext.items():
        w = 4 if name == "GSE178228" else 12
        cov = ["arm", "dose"] if name == "GSE117239" else [] if name == "GSE178228" else ["arm"]
        if name == "GSE117239":
            j = t.dropna(subset=["PASI75"])
            print(name, len(j), "labels agree", sum(j.source75 == j.PASI75))
        for key in disjoint + (["PASI"] if name != "GSE201827" else []):
            adj = cov + [key + "0"]
            feature = [("Baseline", "Four0", adj)]
            if name != "GSE201827":
                feature.append(("Week1", "d1", adj + ["Four0"]))
            if name == "E-MTAB-14509":
                feature.extend(
                    [
                        ("Baseline adjusted", "Four0", adj + ["blood_Four0"]),
                        ("Week1 adjusted", "d1", adj + ["Four0", "blood_Four0", "b1"]),
                        ("Blood Week1", "b1", adj + ["Four0", "blood_Four0", "d1"]),
                    ]
                )
            for mode, k, z1 in feature:
                rows.append(
                    dict(cohort=name, week=w, endpoint=key, feature=mode, **calc(t, key, [k], z1))
                )
        if name == "GSE117239":
            for endpoint in ["PASI", "PASI75", "source75"] + disjoint:
                label = "PASI75" if endpoint == "source75" else endpoint
                y = t.dropna(subset=["d1", endpoint])
                pred[endpoint] = y[[endpoint]].copy()
                for r in lock[lock.target.eq(label)].to_dict(orient="records"):
                    eta = r["constant"] + sum(
                        y[a] * r[a] for a in set(r) & set(y) if np.isfinite(r[a])
                    )
                    pred[endpoint][r["model"]] = eta
                q = pred[endpoint]
                target = q[endpoint].values
                inds = rng.integers(0, len(y), size=(10000, len(y)))

                def metrics(x):
                    if label == "PASI75":

                        def auc(y, v):
                            a = st.rankdata(v, axis=1)
                            n = y.sum(1)
                            return ((a * y).sum(1) - n * (n + 1) / 2) / (n * (y.shape[1] - n))

                        return roc_auc_score(target, x), auc(target[inds], x[inds])
                    else:
                        errs = np.abs(target - x)
                        return errs.mean(), errs[inds].mean(1)

                val = {m: metrics(q[m].values) for m in ["Clinical", "Baseline", "Week1"]}
                for per, after in [
                    ("Clinical", "Baseline"),
                    ("Baseline", "Week1"),
                    ("Clinical", "Week1"),
                ]:
                    s = 1 if label == "PASI75" else -1
                    gain = (val[after][0] - val[per][0]) * s
                    boot = (val[after][1] - val[per][1]) * s
                    lo, hi = np.quantile(boot, [0.025, 0.975])
                    perf.append(
                        dict(
                            cohort=name,
                            endpoint=endpoint,
                            metric="AUROC" if label == "PASI75" else "MAE",
                            n=len(y),
                            base=per,
                            added=after,
                            before=val[per][0],
                            after=val[after][0],
                            gain=gain,
                            lo=lo,
                            hi=hi,
                        )
                    )
    t = adjust(rows, ["feature"])
    print(
        export(t, "trials")
        .query('feature in ["Week1","Baseline"] or p<0.05')
        .round(3)
        .to_string(index=False)
    )
    print(export(perf, "transfer").round(4).to_string(index=False))
    pd.to_pickle(pred, Q / "predictions.pkl")


if __name__ == "__main__":
    test()
