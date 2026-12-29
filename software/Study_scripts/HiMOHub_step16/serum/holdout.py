from analyze import *
from sklearn.linear_model import RidgeCV
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline


def evaluate(g, train, test, fs):
    x = g[fs].values
    y = g.pathology.to_numpy()
    mask = np.isfinite(x[train]).mean(axis=0) >= 0.8
    model = make_pipeline(
        SimpleImputer(strategy="median"),
        StandardScaler(),
        RidgeCV(alphas=np.logspace(-2.0, 4.0, 31)),
    )
    model.fit(x[train][:, mask], y[train])
    prediction = model.predict(x[test][:, mask])
    return prediction, model[-1].alpha_, np.sum(mask)


def run():
    xs = []
    alpha = []
    out = []
    for dx, g in bio.groupby("dx"):
        n = len(g)
        C = clinical[:-1]
        X = {
            "Serum": C + protein,
            "Both": C + protein + sets,
            "Tissue": C + sets,
            "IPSS": C + ["IPSS"],
            "IPSS + tissue": C + ["IPSS"] + sets,
        }
        t = g[["dx", "center", "pathology"]].reset_index(drop=True).copy()
        for k, f in X.items():
            t[k] = np.nan
            for center in ["Berlin", "Erlangen"]:
                test = g.center.eq(center).values
                train = ~test
                p, a, m = evaluate(g, train, test, f)
                t.loc[test, k] = p
                alpha.append([dx, k, center, sum(train), sum(test), m, a])
        assert t.notna().all().all()
        xs.append(t)
        for x, y in [("Serum", "Both"), ("IPSS", "IPSS + tissue"), ("Tissue", "Both")]:
            for center in ["Both", "Berlin", "Erlangen"]:
                j = t if center == "Both" else t[t.center.eq(center)]
                a = abs(j.pathology - j[x])
                b = abs(j.pathology - j[y])
                test = st.ttest_rel(a, b)
                out.append(
                    [
                        dx,
                        center,
                        x,
                        y,
                        len(j),
                        a.mean(),
                        b.mean(),
                        (a - b).mean(),
                        test.confidence_interval().low,
                        test.confidence_interval().high,
                        test.pvalue,
                    ]
                )
    w = pd.DataFrame(
        out, columns="dx holdout base extended n mae_base mae_extended gain lo hi p".split()
    )
    w["q"] = w.groupby(w.holdout.eq("Both")).p.transform(st.false_discovery_control)
    print(w.round(4).to_string(index=False))
    save(w, "Holdout")
    save(pd.concat(xs), "predictions")
    save(
        pd.DataFrame(alpha, columns="dx model holdout n_train n_test features alpha".split()),
        "Training",
    )


if __name__ == "__main__":
    run()
