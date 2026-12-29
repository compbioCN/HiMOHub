"""Partial conjunction tests for recurrent shifts in donor-level regulon scores."""

from common import *
import pandas as pd
from scipy.stats import false_discovery_control

d = pd.read_table(HERE / "donor_effects.tsv.gz", dtype={"code": str}, keep_default_na=False)
strict = d[d.is_discovery == True].copy()
strict["effective_n"] = 1 / (1 / strict.n_case + 1 / strict.n_ref)
strict.sort_values(["effective_n", "profiles", "key"], ascending=[False, False, True], inplace=True)
strict.drop_duplicates(["cluster", "tf", "block"], inplace=True)


def recurrence(d, groups, r):
    t = []
    for k, g in d.groupby(groups):
        if len(g) < r:
            continue
        sign = g.effect.values > 0
        up = np.where(sign, g.p / 2, 1 - g.p / 2)
        down = 1 - up
        ppos = (len(g) - r + 1) * np.sort(up)[r - 1]
        pneg = (len(g) - r + 1) * np.sort(down)[r - 1]
        best = ppos < pneg
        same = sign if best else ~sign
        t.append(
            dict(
                **dict(zip(groups, k)),
                label=g.label.iloc[0],
                sources=len(g),
                n_case=g.n_case.sum(),
                n_ref=g.n_ref.sum(),
                n_same=int(same.sum()),
                n_nominal=int((same & (g.p.values < 0.05)).sum()),
                direction="Higher" if best else "Lower",
                median=np.median(g.effect),
                minimum=g.effect.min(),
                maximum=g.effect.max(),
                p=min(1.0, 2 * min(ppos, pneg)),
                projects="|".join(g.id.astype(str)),
                diseases=" | ".join(g.case),
                nominal_diseases=" | ".join(g.loc[same & (g.p.values < 0.05), "case"]),
            )
        )
    x = pd.DataFrame(t)
    if len(x) == 0:
        return x
    x["q"] = false_discovery_control(x.p)
    return x.sort_values(["q", "p", "n_nominal"], ascending=[True, True, False])


for label, s in [
    ("cell", strict[strict["mode"] == "cell"]),
    ("nucleus", strict[strict["mode"] == "nucleus"]),
]:
    q = s.drop_duplicates(["cluster", "tf", "code"])
    if q.empty:
        continue
    z = recurrence(q, ["cluster", "tf"], 3)
    rep = recurrence(s, ["case", "cluster", "tf"], 2)
    q.to_csv(HERE / ("recurrence_input_" + label + ".tsv.gz"), index=False, sep="\t")
    for k, w in [("multiple_diagnoses", z), ("same_diagnosis", rep)]:
        if len(w):
            print(label, k, len(w), int((w.q < 0.05).sum()))
            print(
                w[w.cluster.ne("Total")]
                .head(7)[
                    [
                        "cluster",
                        "tf",
                        "sources",
                        "n_nominal",
                        "direction",
                        "p",
                        "q",
                        "nominal_diseases",
                    ]
                ]
                .to_string(index=False)
            )
            w.to_csv(
                HERE / ("recurrence_" + k + "_" + label + ".tsv"),
                sep="\t",
                index=False,
                float_format="%.10g",
            )
