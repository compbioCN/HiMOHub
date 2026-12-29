"""Refit proportions on complete parent denominators, with zeros for absent subtypes."""

from aggregate67 import *
from scipy import stats
from collections import defaultdict


def classnames():
    names = defaultdict(set)
    for i in range(260):
        d = g.original(i)
        with np.load(g.SRC / "data" / str(i) / "layout.npz") as f:
            L = f["lineage"]
            S = f["subtype"]
        j, ix = np.unique(S, return_index=True)
        for u, v in zip(j, L[ix]):
            names[d["subtype"][u]["key"].split(".")[0]].add(d["lineage"][v]["label"])
    assert len(names) == 33 and all(len(x) == 1 for x in names.values())
    return dict(Total="All named profiles", **{k: next(iter(x)) for k, x in names.items()})


def contrast(cid):
    c = CAT[cid]
    i = int(c["id"])
    pair = c["paired"]
    index = labelmap(i)
    t = table(cid, False)[0]
    labels = dict(lines)

    def canon(x):
        if x not in index:
            assert x in lines
            return x
        k, v, _ = index[x]
        labels[k] = v
        return k

    t["category"] = t["cluster"].map(canon)
    P = t.groupby(["sid", "category"]).n.sum().unstack(fill_value=0)
    assert np.array_equal(P.Total, P[[k for k in P if k in lines and k != "Total"]].sum(axis=1))
    for lin in P:
        if lin == "Total" or lin not in lines:
            continue
        cols = [k for k in P if k.startswith(lin + ".")]
        assert len(cols) > 0 and np.array_equal(P[lin], P[cols].sum(axis=1))
    items = []
    for key in P:
        if key == "Total":
            continue
        parent = "Total" if key in lines else key.split(".")[0]
        a = t[(t.cluster == parent) & (t.n >= 100)].copy()
        a["count"] = a.sid.map(P[key])
        a["rate"] = a["count"] / a.n * 100
        assert a.sid.is_unique and a["rate"].between(0, 100).all()
        if SRC[cid] == 9:
            design = orig.prep(a, cid.split("__")[1])
            if design is None:
                continue
            a, X, _ = design
            if (a["count"] >= 5).sum() < 5:
                continue
            est, lo, hi, p = orig.linear(X, a.rate.values)
            method = "Robust linear model (HC3)"
        else:
            if pair:
                a = a[a.donor.isin(a.donor.value_counts().loc[lambda s: s == 2].index)]
            if min(a.group.sum(), len(a) - a.group.sum()) < (5 if pair else 3):
                continue
            if SRC[cid] == 27:
                if a.loc[a["count"] >= 5, "donor"].nunique() < min(5, a.donor.nunique()):
                    continue
            elif (a["count"] >= 5).sum() < 5:
                continue
            a = a.sort_values("donor")
            if pair:
                assert np.array_equal(a[a.group == 1].donor, a[a.group == 0].donor)
            x, y = (a[a.group == k].rate.to_numpy() for k in [1, 0])
            se = (
                np.std(x - y, ddof=1) / np.sqrt(len(x))
                if pair
                else np.sqrt(x.var(ddof=1) / len(x) + y.var(ddof=1) / len(y))
            )
            if se < 1e-12:
                continue
            test = stats.ttest_rel(x, y) if pair else stats.ttest_ind(x, y, equal_var=False)
            est = x.mean() - y.mean()
            p = test.pvalue
            lo, hi = test.confidence_interval()
            method = "Paired t test" if pair else "Welch t test"
        x, y = (a[a.group == k].rate.to_numpy() for k in [1, 0])
        assert np.isfinite([p, lo, hi, est]).all()
        items.append(
            dict(
                cluster=key,
                label=labels[key],
                level="class" if parent == "Total" else "subtype",
                n_case=len(x),
                n_ref=len(y),
                case_mean=float(x.mean()),
                ref_mean=float(y.mean()),
                effect=float(est),
                lo=float(lo),
                hi=float(hi),
                p=float(p),
                q=None,
                denominator=lines[parent],
                method=method,
                small=min(len(x), len(y)) < 5,
            )
        )
    if items:
        for v, q in zip(items, stats.false_discovery_control([r["p"] for r in items])):
            v["q"] = float(q)
    items.sort(key=lambda x: (x["q"], x["p"]))
    assert len(items) == len({(r["label"], r["level"]) for r in items})
    old = {
        r["cluster"]: r
        for r in AB.get(cid, [])
        if r["cluster"] not in index or len(index[r["cluster"]][2]) == 1
    }
    fresh = {v["cluster"]: v for v in items if "_" not in v["cluster"]}
    error = []
    for k in set(old) | set(fresh):
        if k not in old or k not in fresh:
            error.append([k, "new" if k in fresh else "absent"])
            continue
        for field in ["n_case", "n_ref", "case_mean", "ref_mean", "effect", "lo", "hi", "p"]:
            x = old[k][field]
            y = fresh[k][field]
            if not np.isclose(x, y, rtol=2e-7, atol=2e-9):
                error.append([k, field, x, y])
    return cid, items, error


if __name__ == "__main__":
    os.umask(0o077)
    lines = classnames()
    (D / "classes.json").write_text(json.dumps(lines))
    with multiprocessing.get_context("fork").Pool(10) as pool:
        result = pool.map(contrast, CAT)
    out = {k: v for k, v, _ in result}
    issues = {k: q for k, _, q in result if q}
    print(
        "tests",
        sum(map(len, out.values())),
        "unmerged QA",
        len(issues),
        "contrasts with differences",
    )
    (D / "abundance.json").write_text(json.dumps(out, allow_nan=False))
    (D / "checks.json").write_text(json.dumps(issues, allow_nan=False))
