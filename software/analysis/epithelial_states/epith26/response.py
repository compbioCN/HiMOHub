"""Parallel responses and nonlesional shifts. All contrasts are within person first."""

from analysis import *

sig, terms, genes, data = pd.read_pickle(Q / "pairs.pkl")
cat = [
    "Epidermal defense",
    "Reactive keratins",
    "Proliferation",
    "Inflammatory RNA",
    "T cell markers",
    "IFN response",
    "Residency markers",
    "Intestinal keratin set",
]


def add(y):
    u = y[cat].copy()
    u["Restricted defense"] = y[["S100A7", "PI3", "LCN2", "SERPINB3", "SERPINB4"]].mean(1)
    u["Paired PASI markers"] = y[["S100A7", "S100A9", "SERPINB3"]].mean(1)
    return u


def differences(y):
    u = add(y)
    return pd.DataFrame(
        {
            left + " vs " + right: u[left] - u[right]
            for left in [
                "Epidermal defense",
                "Restricted defense",
                "T cell markers",
                "Residency markers",
            ]
            for right in ["Reactive keratins", "Proliferation", "Inflammatory RNA", "IFN response"]
        }
    )


def paired(a, b):
    y = []
    for m, x in zip(a, b):
        p = len(m) / sum(map(len, a))
        for v, s in [(m, 1), (x, -1)]:
            y.append(v * (p * s * sum(map(len, a + b)) / len(v)))
    r = infer(y)
    r.studies = len(a)
    return r


def compare(cs, tag):
    rows = []
    for ep in data[cs[0], "Active"]:
        ac = [differences(data[c, "Active"][ep]) for c in cs]
        pl = [differences(data[c, "Placebo"][ep]) for c in cs]
        for arm, r in [
            ("Active", infer(ac)),
            ("Placebo", infer(pl)),
            ("Difference", paired(ac, pl)),
        ]:
            r["q"] = st.false_discovery_control(r.p)
            r["scope"] = tag
            r["arm"] = arm
            r["endpoint"] = ep
            rows.append(r)
    return pd.concat(rows)


r = pd.concat(
    [compare(maincodes, "All"), compare(maincodes[1:], "AD")]
    + [compare([k], "GSE" + k) for k in maincodes]
)
save(r, "contrast")
print(
    r.query("scope=='All' and arm=='Active' and endpoint in ['Gap change','Follow-up']")
    .loc[lambda t: t.feature.str.startswith("Epidermal")]
    .round(4)
    .to_string(index=False)
)
s = []
for c in maincodes:
    for arm in ["Active", "Placebo"]:
        d = data[c, arm]
        for k in cat:
            y = d["Follow-up"][k]
            b = d["Vs baseline reference"][k]
            # A swap is a positive local gap despite being at or below the pretreatment reference.
            s.append(
                dict(
                    study="GSE" + c,
                    arm=arm,
                    feature=k,
                    people=len(y),
                    below_both=int(((b <= 0) & (y <= 0)).sum()),
                    above_both=int(((b > 0) & (y > 0)).sum()),
                    above_current=int(((b <= 0) & (y > 0)).sum()),
                    above_original=int(((b > 0) & (y <= 0)).sum()),
                )
            )
a = pd.DataFrame(s)
a = pd.concat(
    [a, a.groupby(["arm", "feature"]).sum(numeric_only=True).reset_index().assign(study="All")]
)
a["p"] = [
    st.binomtest(row.above_current, row.above_original + row.above_current).pvalue
    if row.above_original + row.above_current > 0
    else 1
    for row in a.itertuples()
]
a["q"] = a.groupby(["arm", "study"]).p.transform(st.false_discovery_control)
save(a, "references")
print(a[(a.feature == "Epidermal defense")].round(4).to_string(index=False))
# Clinically improved AD within the active treatment arm. EASI is measured per person.
t = pd.read_pickle(W / "follow/private/skin.pkl")["130588"]
v = t.groupby(["donor_id", "week"]).clinical
assert v.nunique().max() <= 1
v = v.first().unstack()
d = data["130588", "Active"]
ix = d["Follow-up"].index
fraction = (1 - v[16] / v[0]).loc[ix]
assert fraction.notna().all()
ctx = []
for label, patients in [
    ("EASI75", fraction.index[fraction >= 0.75]),
    ("EASI90", fraction.index[fraction >= 0.9]),
    ("EASI below 4", fraction.index[v.loc[ix, 16] < 4]),
]:
    print(label, len(patients))
    if len(patients) < 5:
        continue
    for ep in ["Follow-up", "Gap change", "Reference change"]:
        u = d[ep].loc[patients, cat]
        z = infer([u])
        z["endpoint"] = ep
        z["response"] = label
        ctx.append(z)
z = pd.concat(ctx)
z["q"] = st.false_discovery_control(z.p)
save(z, "clinical")
print(z[(z.feature == "Epidermal defense")].round(4).to_string(index=False))
# The inflammatory RNA score uses no genes in the epithelial panels.
metadata = []
for scope, cs in [("All", maincodes), ("AD", maincodes[1:]), ("GSE201827", maincodes[:1])]:
    for grp in ["Active", "Placebo"]:
        for ep in ["Inflammatory RNA", "Reactive keratins"]:
            for level in [0, 0.25]:
                vs = []
                for c in cs:
                    v = data[c, grp]["Follow-up"]
                    v = v.loc[v[ep] <= level]
                    if len(v) >= 3:
                        vs.append(v[[k for k in cat if k != ep]])
                if len(vs) != len(cs) or sum(map(len, vs)) < 8:
                    continue
                z = infer(vs)
                z["scope"] = scope
                z["arm"] = grp
                z["threshold"] = level
                z["selector"] = ep
                metadata.append(z)
z = pd.concat(metadata)
z["q"] = st.false_discovery_control(z.p)
save(z, "low")
print(z[(z.feature == "Epidermal defense") & (z.scope == "All")].round(4).to_string(index=False))
g = pd.read_pickle(Q / "complete.pkl")
u = g[
    (g.scope == "All")
    & (g.arm == "Active")
    & (g.endpoint == "Follow-up")
    & (g.family == "Gene")
    & (g.q < 0.05)
]
save(u, "hits")
chosen = sorted(set(sig.loc[cat, "genes"].str.split("|").sum() + ["FABP5", "AKR1B10"]))
save(
    g[
        g.p.notna()
        & (g.feature.isin(chosen))
        & g.endpoint.isin(
            ["Baseline", "Follow-up", "Gap change", "Week 52", "Reference change", "Lesion change"]
        )
        & (g.scope != "AD")
        & (g.arm != "Placebo")
    ],
    "genes",
)
