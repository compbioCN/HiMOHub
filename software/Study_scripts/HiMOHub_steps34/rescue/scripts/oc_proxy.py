from inspect_data import *
from design import *
import numpy as np
from scipy.stats import mannwhitneyu, false_discovery_control
import gzip

b = wb(Path("sources") / oc)
s = b.worksheets[0]
assert s.title == "results"
rows = list(s.iter_rows())


def style(x):
    return b._cell_styles[getattr(x, "_style_id", 0)].fillId


assert rows[600][0].value == "S/N < 10" and style(rows[600][0]) == 2
assert rows[602][0].value.startswith("0 : N.D.")
assert rows[603][1].value.startswith("Detected, but") and style(rows[603][0]) == 3
ss = [
    dict(
        sample_id=rows[4][i].value,
        subject=str(rows[4][i].value)[:-1],
        stimulus=rows[4][i].value[-1],
        arm=str(rows[2][i].value).strip(),
    )
    for i in range(7, 96)
]
assert len(set(r["subject"] for r in ss)) == 45
assert len(set((r["subject"], r["arm"]) for r in ss)) == 45
assert len(set(r["sample_id"] for r in ss)) == 89
write("proxy_samples.tsv", ss)
matrix = []
ann = []
for r in rows[5:600]:
    v = r[7:96]
    assert all(c.value is None for c in v) or all(c.value is not None for c in v)
    if v[0].value is None:
        continue
    assert all(style(c) in [0, 2] for c in v) and all(c.value >= 0 for c in v)
    q = np.array([c.value if style(c) == 0 else 0 for c in v])
    if (q > 0).sum() <= len(ss) / 2:
        continue
    assert r[2].value and r[4].value
    ann.append(
        dict(
            feature="Keio:" + r[2].value,
            name=r[4].value,
            kegg=r[3].value,
            qualified=(q > 0).sum(),
            low_signal=sum(style(c) == 2 for c in v),
            non_detect=sum(c.value == 0 for c in v),
        )
    )
    matrix.append(q)
assert len(ann) == len(set(r["feature"] for r in ann)) == 51
write("proxy_metabolites.tsv", ann)
x = np.array(matrix)


def fit(a, b):
    z = np.sign(a[:, None] - b[None, :])
    ef = z.mean()
    se = np.sqrt(z.mean(axis=0).var(ddof=1) / len(b) + z.mean(axis=1).var(ddof=1) / len(a))
    p = mannwhitneyu(a, b, alternative="two-sided", method="asymptotic").pvalue
    return ef, se, max(-1, ef - 1.96 * se), min(1, ef + 1.96 * se), p


for k, q1, q0 in [("A", 25, 19), ("B", 25, 20)]:
    i1 = [i for i, r in enumerate(ss) if r["stimulus"] == k and r["arm"] == "candida"]
    i0 = [i for i, r in enumerate(ss) if r["stimulus"] == k and r["arm"] == "control"]
    assert len(i1) == q1 and len(i0) == q0
    de = []
    key = "PMC9786753__" + k
    for row, a in zip(x, ann):
        coef, se, lo, hi, p = fit(row[i1], row[i0])
        de.append(
            dict(
                contrast=key,
                feature=a["feature"],
                symbol="",
                effect=coef,
                se=se,
                lo=lo,
                hi=hi,
                p=p,
                fdr=None,
                avg_expr="",
            )
        )
    for d, f in zip(de, false_discovery_control([v["p"] for v in de])):
        d["fdr"] = f
    print(key, len(de), sum(v["p"] < 0.05 for v in de), sum(v["fdr"] < 0.05 for v in de))
    with gzip.open("work/" + key + ".de.tsv.gz", "wt") as f:
        w = csv.DictWriter(f, fieldnames=list(de[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(de)
