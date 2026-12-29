"""Rank-based lipid class comparisons, keeping specimens as the unit."""

from bc import *

d = D / "metabolite"
f = [r for r in rows(d / "features.tsv.gz") if r["project"] == "MetaboLights/MTBLS4684"]
fid = f[0]["file_id"]
m = np.load(d / "input" / (fid[:16] + ".npz"))
assert list(m["feature_keys"]) == [r["feature_key"] for r in f]
sample = {
    r["sample_key"]: r["source_group"] for r in rows(d / "samples.tsv.gz") if r["file_id"] == fid
}
groups = np.array([sample[j] for j in m["sample_keys"]])
eligible = np.isin(groups, ["control", "periodontitis"])
case = groups[eligible] == "periodontitis"
assert len(case) == 64 and case.sum() == 32
X = m["values"][:, eligible]
assert np.isfinite(X).all() and X.min() > 0


# Reduce multiply named peaks to one score per literal annotation for the primary summary.
def cls(r):
    s = r["source_label"]
    if "Cholesteryl ester" in s:
        return "CE"
    if s.startswith("PE P-"):
        return "PE_P"
    return s.split()[0]


key = [re.sub(r"\s+", "", r["source_label"]).strip(";") for r in f]
count = Counter(key)
cl = [cls(r) for r in f]
row = [
    dict(
        feature_key=v["feature_key"],
        source_label=v["source_label"],
        label_key=k,
        category=c,
        rows=count[k],
    )
    for v, k, c in zip(f, key, cl)
]
write("lipid_features.tsv", row)
rng = np.random.default_rng(20261218)
perm = rng.random((19999, len(case))).argsort(1) < case.sum()
coef = perm / case.sum() - (~perm) / (~case).sum()


def stats(y):
    a = y[:, case]
    b = y[:, ~case]
    d = a.mean(1) - b.mean(1)
    pm = (1 + (np.abs(coef @ y.T) >= np.abs(d[None, :]) - 1e-11).sum(0)) / 20000
    va = a.var(1, ddof=1) / a.shape[1]
    vb = b.var(1, ddof=1) / b.shape[1]
    df = (va + vb) ** 2 / (va**2 / (a.shape[1] - 1) + vb**2 / (b.shape[1] - 1))
    ci = t.ppf(0.975, df) * np.sqrt(va + vb)
    return d, d - ci, d + ci, pm


classes = sorted(set(cl))
rows0 = []
profiles = []
raw = np.log2(X)
centered = raw - np.median(raw - np.median(raw, axis=1)[:, None], axis=0)
for run, z in [("equal_label", raw), ("all_peaks", raw), ("centered", centered)]:
    R = 100 * (rankdata(z, axis=1) - 0.5) / len(case)
    Y = []
    labels0 = []
    for v in classes:
        ix = [i for i, lab in enumerate(cl) if lab == v]
        ids = sorted(set(key[i] for i in ix))
        if len(ids) < 5:
            continue
        signal = (
            R[ix].mean(0)
            if run == "all_peaks"
            else np.array([R[[i for i in ix if key[i] == s]].mean(0) for s in ids]).mean(0)
        )
        Y.append(signal)
        labels0.append((v, len(ids), len(ix)))
        if run == "equal_label":
            for who, g, y in zip(m["sample_keys"][eligible], case, signal):
                profiles.append(dict(specimen=who, case=int(g), category=v, score=y))
    for (v, k, n), e, l, h, p in zip(labels0, *stats(np.array(Y))):
        rows0.append(
            dict(
                project="MetaboLights/MTBLS4684",
                file_id=fid,
                run=run,
                category=v,
                n_label=k,
                n_peak=n,
                n1=sum(case),
                n0=sum(~case),
                effect=e,
                lo=l,
                hi=h,
                p=p,
            )
        )
    adjust([r for r in rows0 if r["run"] == run])
write("lipid_scores.tsv", profiles)
write("lipid_classes.tsv", rows0)
print([(r["category"], r["run"], round(r["effect"], 2), round(r["q"], 5)) for r in rows0])
# Exhaustive oral signals, retain source names including tentative annotations.
features = {
    r["feature_key"]: r
    for r in rows(d / "features.tsv.gz")
    if r["project"].endswith(("MTBLS8357", "MTBLS16284", "MTBLS4684"))
}
c = {r["contrast"]: r for r in rows(d / "summary.tsv")}
out = []
per = defaultdict(list)
for v in rows(d / "evidence.tsv.gz"):
    if v["feature_key"] not in features:
        continue
    a = features[v["feature_key"]]
    r = dict(
        project=v["project"],
        contrast=v["contrast"],
        feature_key=v["feature_key"],
        source_label=a["source_label"],
        db_id=a["db_id"],
        source_unit=a["source_unit"],
        tissue=v["tissue"],
        n1=v["n1"],
        n0=v["n0"],
        effect=v["effect"],
        scale=v["scale"],
        p=v["p"],
        fdr=v["fdr"],
        stable=v["stable"],
        global_shift_effect=v["panel_adjusted_effect"],
        global_shift_q=v["panel_adjusted_q"],
        shift_consistent=v["panel_concordant"],
    )
    out.append(r)
    per[v["contrast"]].append(v)
write("oral_metabolites.tsv", out)
labels = {
    j: set(features[v["feature_key"]]["display_label"].casefold() for v in vv)
    for j, vv in per.items()
}
write(
    "metabolic_overlap.tsv",
    [
        dict(
            assay_1=i,
            assay_2=j,
            n_shared_label=len(labels[i] & labels[j]),
            shared_label="|".join(sorted(labels[i] & labels[j])),
        )
        for i, j in itertools.combinations(labels, 2)
    ],
)
