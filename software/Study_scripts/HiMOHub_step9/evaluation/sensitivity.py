"""Keep the learned weights and study selections fixed while tightening the eligible source sets."""

from pathlib import Path
import numpy as np, pandas as pd, os
from scipy.stats import false_discovery_control, t

P = Path(__file__).resolve().parent
os.chdir(P / "bulk")


def read(f):
    return pd.read_csv(f + ".tsv", sep="\t", dtype={"idx": str})


c = read("contexts")
a = read("comparisons")
a = a[a["旧组织合并候选"] == "是"].copy()
c = c.merge(
    a[["idx", "project", "reference_label", "明示健康且每臂至少5单位"]],
    on=["idx", "project"],
    validate="one_to_one",
)
assert len(c) == 274
c["strict"] = (c.reference_label == "明示健康") & c.n1.ge(5) & c.n0.ge(5)
assert sum(c.strict) == 99 and (c.strict == (c["明示健康且每臂至少5单位"] == "是")).all()
e = read("effects").merge(c[["idx", "reference_label", "strict"]], on="idx", validate="many_to_one")
e.to_csv("reanalysis_input.tsv", sep="\t", index=False)
rows = []
for m, b in e.groupby("module"):
    train = b[b["split"] == "discovery"].iloc[0]
    s = b[b["split"] != "discovery"]
    for tag, w in [
        ("any", s),
        ("healthy", s[s.strict]),
        ("all_healthy", s[s.strict & bool(train.strict)]),
        ("cross", s[s["split"] == "cross"]),
        ("within", s[s["split"] == "within"]),
    ]:
        n = len(w)
        sgn = np.sign(train.effect)
        qq = np.sort(np.where(w.effect * sgn > 0, w.p / 2, 1 - w.p / 2))
        mean = w.effect.mean()
        half = t.ppf(0.975, n - 1) * w.effect.sem() if n > 1 else np.nan
        rows.append(
            dict(
                module=m,
                top_gene=train.top_gene,
                scenario=tag,
                train_strict=train.strict,
                n=n,
                aligned=(w.effect * sgn > 0).sum(),
                mean=mean,
                lo=mean - half,
                hi=mean + half,
                p_two=min(1, (n - 1) * qq[1]) if n > 1 else 1.0,
                p_one=min(1, n * qq[0]) if n else 1.0,
                sources="|".join(w.project),
            )
        )
d = pd.DataFrame(rows)
for c in ["one", "two"]:
    d["q_" + c] = d.groupby("scenario")["p_" + c].transform(false_discovery_control)
d.to_csv("sensitivity.tsv", sep="\t", index=False)
tst = read("tests")
c = d[d.scenario == "any"].merge(tst, on="module")
assert abs(c.q_two_x - c.q_two_y).max() < 1e-12 and abs(c.q_one_x - c.q_one_y).max() < 1e-12
print(
    d.groupby("scenario").agg(
        n1=("n", lambda x: sum(x >= 1)),
        n2=("n", lambda x: sum(x >= 2)),
        q1=("q_one", lambda x: sum(x < 0.05)),
        q2=("q_two", lambda x: sum(x < 0.05)),
    )
)
print(
    d[d.module.isin(["0601_Skin_11", "0102_Blood_12", "0202_Colon_07", "0102_Blood_06"])]
    .drop(columns="sources")
    .to_string(index=False)
)
