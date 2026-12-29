"""Within-pair resampling of cells and thinning UMI, then estimate contrasts per participant."""

from tcells import *

rng = np.random.default_rng(2205107)
reps = 300


def thin(x, depth):
    tot = x[:, -1].copy()
    n = depth.copy()
    out = np.zeros_like(x[:, :-1])
    for j, v in enumerate(x[:, :-1].T):
        assert np.all(tot >= v) and np.all(tot >= n)
        out[:, j] = rng.hypergeometric(v, tot - v, n)
        n -= out[:, j]
        tot -= v
    return np.log2(1 + out * 1e6 / depth[:, None])


def down(a, b, stratified):
    res = np.zeros((2, reps, len(features) + 1), dtype="int64")
    groups = (
        [(a, b)]
        if not stratified
        else [
            (a[a.cluster == j], b[b.cluster == j]) for j in sorted(set(a.cluster) & set(b.cluster))
        ]
    )
    size = 0
    for u, v in groups:
        k = min(len(u), len(v))
        if k < 5:
            continue
        size += k
        for j, frame in enumerate([u, v]):
            x = frame[features + ["depth"]].values
            if len(x) == k:
                res[j] += x.sum(0)
            else:
                ids = np.array([rng.choice(len(x), k, replace=False) for _ in range(reps)])
                res[j] += x[ids].sum(1)
    if size < 20:
        return
    total = np.minimum(res[0, :, -1], res[1, :, -1])
    dif = thin(res[1], total) - thin(res[0], total)
    return size, total.mean(), dif


def apply(code):
    md, *_ = load(code)
    a = pair(md, code)
    tu = pd.read_pickle(Q / ("T" + code + ".pkl"))
    t = pd.read_pickle(Q / (code + ".pkl")).drop_duplicates("unit")
    if code == "282122":
        t = t[t.arm == "case"].copy()
    else:
        u = pd.read_table(P / "units.tsv")
        u = u[u.project == "GEO/GSE278330"].copy()
        u["gsm"] = [
            json.loads((S / c).with_name("meta.json").read_text())["name"].split("_")[0]
            for c in u.matrix
        ]
        h = pd.read_pickle(V / "follow/private/meta.pkl")
        u = u.join(h[h.project == "GEO/GSE278330"].set_index("sample_id")[["title"]], on="gsm")
        u["donor"] = u.title.str.split("_").str[0]
        u["site"] = "Skin"
        u["treatment"] = np.where(u.title.str.contains("_postTx_"), "Post", "Pre")
        u["inflammation"] = np.where(u.title.str.contains("_NL_"), "N", "I")
        t = t.join(u[["donor", "site", "treatment", "inflammation"]], on="unit")
    t["state"] = t.inflammation.str[0]
    cols = ["donor", "site", "treatment", "state"]
    t = t.merge(md.reset_index()[cols + ["key"]], on=cols, validate="m:1")
    tu = tu.join(t.set_index("unit")["key"], on="unit")
    out = []
    for row in a.itertuples():
        f = tu[tu.key == row.key]
        h = tu[tu.key == row.key_after]
        for strat in [False, True]:
            d = down(f, h, strat)
            if d is None:
                continue
            n, total, x = d
            vals = x.mean(0)
            u, v = vals[:5].mean(), vals[5:].mean()
            out.append(
                [
                    code,
                    row.arm,
                    row.donor,
                    row.site,
                    "Subtypes" if strat else "Lineage",
                    n,
                    total,
                    u,
                    v,
                    u - v,
                    *vals,
                ]
            )
    return pd.DataFrame(
        out,
        columns=[
            "study",
            "history",
            "donor",
            "site",
            "matching",
            "cells",
            "umis",
            "Residency",
            "T17",
            "Gap",
        ]
        + features,
    )


z = pd.concat([apply(c) for c in ["278330", "282122"]], ignore_index=True)
z.to_pickle(Q / "equalized.pkl")
rows = []
for (code, arm, strat), d in z.groupby(["study", "history", "matching"]):
    t = d.groupby("donor").mean(numeric_only=True)
    if len(t) < 6:
        continue
    for k in ["Residency", "T17", "Gap"] + features:
        rows.append(
            [
                code,
                arm,
                strat,
                "Gene" if k in features else "Score",
                k,
                len(d),
                len(t),
                d.cells.sum(),
                d.umis.sum(),
                int((t[k] > 0).sum()),
                *test(t[k]),
            ]
        )
s = adjust(
    pd.DataFrame(
        rows,
        columns="study history matching level response pairs people matched_cells_per_visit mean_total_umis_per_visit positive beta lo hi p".split(),
    ),
    ["matching", "level"],
)
export(s, "equalized")
print(s.query("level=='Score' and history in ['Skin','IN']").round(4).to_string(index=False))
