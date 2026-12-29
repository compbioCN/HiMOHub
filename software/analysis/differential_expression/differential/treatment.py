from design import *
import itertools

u = []
for f in sorted((D / "specs").glob("x068*.pkl")):
    x = pd.read_pickle(f)
    a = x[x.lineage.eq("T")].copy()
    y = (
        a.groupby(["donor", "diagnosis_code", "site", "treatment", "cluster"])
        .n.sum()
        .unstack(fill_value=0)
    )
    z = a.groupby(["donor", "diagnosis_code", "site", "treatment"]).inflammation.agg(
        lambda g: ",".join(sorted(set(g)))
    )
    assert len(y) == 2 * a.donor.nunique()
    C = y.sum(axis=1)
    assert C.min() >= 100
    frame = pd.DataFrame(
        {
            "Total": C,
            "Treg": y["T.09"],
            "MAIT": y["T.13"],
            "rTreg": 100 * y["T.09"] / C,
            "rMAIT": 100 * y["T.13"] / C,
            "balance": np.log2((y["T.09"] + 0.5) / (y["T.13"] + 0.5)),
            "status": z,
        }
    )
    u.append(frame.reset_index())
t = pd.concat(u, ignore_index=True)
assert t.groupby("donor").diagnosis_code.nunique().max() == 1
key = ["donor", "diagnosis_code", "site"]
b = t[t.treatment.eq("Pre")].set_index(key)
a = t[t.treatment.eq("Post")].set_index(key).reindex(b.index)
v = ["balance", "rTreg", "rMAIT"]
change = a[v] - b[v]
change["status"] = b.status + " to " + a.status
for k in v:
    change[k + "_pre"] = b[k]
    change[k + "_post"] = a[k]
write(change.reset_index(), D / "tx_pairs_private.tsv")
vals = change.reset_index().groupby(key[:2]).mean(numeric_only=True).reset_index()
rows = []
for dx, m in [("All", vals), *list(vals.groupby("diagnosis_code"))]:
    for field in v:
        d = m[field]
        t = stats.ttest_1samp(d, 0)
        conf = t.confidence_interval()
        rows.append(
            dict(
                dx=dx,
                metric=field,
                analysis="within",
                n=len(m),
                delta=d.mean(),
                positive=d.gt(0).sum(),
                lo=conf.low,
                hi=conf.high,
                p=t.pvalue,
            )
        )
s = pd.DataFrame(rows)
s["q"] = stats.false_discovery_control(s.p.to_numpy())
write(s, D / "tx_tests.tsv")
print(s.round(4).to_string(index=False))
print(change.status.value_counts().to_dict())
write(vals, D / "tx_private.tsv")
d = change.reset_index()
d = d[d.status.isin(["Inflamed to Non_Inflamed", "Inflamed to Inflamed"])]
t = d.groupby(["donor", "diagnosis_code", "status"])[v].mean().reset_index()
print(t.groupby(["diagnosis_code", "status"])[v].mean())
print("Overlap", t.donor.duplicated().sum())
d["fraction"] = d.status.eq("Inflamed to Non_Inflamed").astype(float)
a = d.groupby(["donor", "diagnosis_code"]).mean(numeric_only=True).reset_index()
print("donors", len(a), a.fraction.value_counts())
write(a, D / "resolution_private.tsv")
rows = []
for marker in v:
    x = np.column_stack(
        [np.ones(len(a)), a.fraction, a.diagnosis_code.eq("02.02"), a[marker + "_pre"]]
    )
    y = a[marker].values
    P = np.linalg.pinv(x)
    b = P @ y
    residual = y - x @ b
    se = np.sqrt(np.sum((P[1] * residual / (1 - (x * P.T).sum(axis=1))) ** 2))
    df = len(a) - x.shape[1]
    h = stats.t.ppf(0.975, df) * se
    rows.append(
        dict(
            metric=marker,
            n=len(a),
            delta=b[1],
            lo=b[1] - h,
            hi=b[1] + h,
            p=stats.t.sf(abs(b[1] / se), df) * 2,
        )
    )
r = pd.DataFrame(rows)
r["q"] = stats.false_discovery_control(r.p.to_numpy())
write(r, D / "resolution.tsv")
print(r)
