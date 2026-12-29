"""Estimate the mean shift over diagnoses, a distinct target from partial-conjunction replication."""

from common import *
import pandas as pd
from scipy.stats import false_discovery_control, t
from scipy.special import gammaln
from scipy.optimize import brentq
from functools import lru_cache


@lru_cache(maxsize=200)
def contrast_precision(key):
    with np.load(HERE / "models" / (key + ".npz")) as a:
        x = a["X"]
    b = np.linalg.pinv(x)[1]
    return b @ b


def meta(a):
    k = len(a)
    y = a.g.values
    variance = a.var_g.values

    def fit(tau2):
        w = 1 / (variance + tau2)
        out = np.average(y, weights=w)
        q = np.sum(w * (y - out) ** 2)
        return out, q, w.sum()

    _, Q, _ = fit(0)
    i2 = max(0, 1 - (k - 1) / max(Q, 1.0e-9))
    tau2 = 0 if Q <= k - 1 else brentq(lambda v: fit(v)[1] + 1 - k, 0, 1000)
    z, disp, W = fit(tau2)
    se = np.sqrt(max(1.0, disp / (k - 1)) / W)
    ci = t.ppf(0.975, k - 1) * se
    p = t.sf(abs(z / se), k - 1) * 2
    return dict(
        cluster=a.cluster.iloc[0],
        label=a.label.iloc[0],
        tf=a.tf.iloc[0],
        sources=k,
        cases=a.n_case.sum(),
        refs=a.n_ref.sum(),
        higher=int((y > 0).sum()),
        g=z,
        se=se,
        lo=z - ci,
        hi=z + ci,
        p=p,
        tau2=tau2,
        I2=i2,
        diseases=" | ".join(a.case),
    )


if __name__ == "__main__":
    df = pd.read_table("recurrence_input_cell.tsv.gz")
    df["Xvar"] = df.key.map(contrast_precision)
    J = np.exp(gammaln(df.df / 2) - 0.5 * np.log(df.df / 2) - gammaln((df.df - 1) / 2))
    df["g"] = J * df.effect * np.sqrt(df.Xvar) / df.se
    df["var_g"] = df.Xvar + (df.g**2) / (2 * df.df)
    df.to_csv("meta_input.tsv.gz", sep="\t", index=False, float_format="%.10g")
    m = pd.DataFrame([meta(q) for _, q in df.groupby(["cluster", "tf"]) if len(q) >= 5])
    m["q"] = false_discovery_control(m.p)
    m.sort_values("q", inplace=True)
    m.to_csv("mean_shifts.tsv", sep="\t", index=False, float_format="%.10g")
    print(len(m), sum(m.q < 0.05))
    print(
        m[["cluster", "tf", "sources", "higher", "g", "lo", "hi", "p", "q", "I2"]]
        .head(15)
        .to_string(index=False)
    )
