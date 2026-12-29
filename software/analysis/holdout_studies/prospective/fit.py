from prep import *
from sklearn.linear_model import LogisticRegression, LinearRegression
import json


def train():
    base, paired = pd.read_pickle(Q / "paired.pkl")
    d = paired["PsO", 12].copy()
    wk = paired["PsO", 1]
    assert wk.index.equals(d.index)
    d["d1"] = wk.Four - wk.Four0
    d["b1"] = wk.blood_Four - wk.blood_Four0
    d["dose"] = d.arm * 0
    d["earlyPASI"] = wk.PASI
    d.to_pickle(Q / "discovery.pkl")
    coefficients = []
    for target in ["PASI", "PASI75"] + disjoint:
        for name, features in [
            ("Clinical", []),
            ("Baseline", ["Four0"]),
            ("Week1", ["Four0", "d1"]),
        ]:
            f = [("PASI0" if target == "PASI75" else target + "0"), "arm", *features]
            method = (
                LogisticRegression(C=1, solver="lbfgs", max_iter=10000)
                if target == "PASI75"
                else LinearRegression()
            )
            model = method.fit(d[f], d[target])
            coefficients.append(
                dict(
                    target=target,
                    model=name,
                    n=len(d),
                    constant=float(np.ravel(model.intercept_)[0]),
                    **dict(zip(f, np.ravel(model.coef_))),
                )
            )
    export(coefficients, "locked")


if __name__ == "__main__":
    train()
