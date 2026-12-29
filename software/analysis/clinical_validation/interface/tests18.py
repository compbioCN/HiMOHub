from regions18 import *


def est(x):
    x = pd.Series(x).dropna().values
    if len(x) < 3 or x.std() == 0:
        return None
    lo, hi = stats.t.interval(0.95, len(x) - 1, loc=x.mean(), scale=stats.sem(x))
    return dict(n=len(x), effect=x.mean(), lo=lo, hi=hi, p=stats.ttest_1samp(x, 0).pvalue)


def test(x, keys, target, name, fisher=False):
    out = []
    for key, y in x.groupby(keys):
        z = est(y[target])
        if z:
            if fisher:
                z.update({j: np.tanh(z[j]) for j in ["effect", "lo", "hi"]})
            out.append(dict(zip(keys, key)) | z)
    t = pd.DataFrame(out)
    t["q"] = stats.false_discovery_control(t.p)
    save(t, name, U)
    return t


def localread(s):
    return read(I / (s + ".tsv"))


def run():
    # Segmented neighborhoods
    a = localread("segmented")
    f = ["organ", "center", "signal", "model"]
    b = localread("abundance")
    save(
        b.groupby(["organ", "center", "signal"])
        .agg(
            samples=("unit", "nunique"),
            cells=("n", "sum"),
            positive=("positive", "sum"),
            mean_expression=("avg", "mean"),
        )
        .reset_index(),
        "coverage",
        U,
    )
    test(a, f, "delta", "cells")
    match = (
        a.query('model=="AddT"')
        .pivot(index=["organ", "unit", "center"], columns="signal", values="delta")
        .reset_index()
    )
    paired = pd.concat(
        [
            match.assign(pair=k + " vs CXCL8", change=match[k] - match.CXCL8)
            for k in ["CXCL9", "CXCL10"]
        ]
    )
    test(paired, ["organ", "center", "pair"], "change", "markerDiff")
    test(a.query('dx not in ["Ctrl","HC"]'), f, "delta", "affected")
    # Regional estimates
    x = localread("regions")
    t = x.groupby(["src", "study", "donor", "group", "signal"]).delta.mean().reset_index()
    save(t, "region_units")
    d = t[t.group.isin(["lesion", "disease"])].copy()
    scope = d.groupby(["src", "study", "signal"]).size().reset_index(name="units")
    save(scope, "regionalN", U)
    test(d, ["src", "study", "signal"], "delta", "shifts")
    cross = d.pivot(index=["src", "study", "donor"], columns="signal", values="delta")
    contrasts = [
        ("CXCL10", "CXCL8"),
        ("CXCL9", "CXCL8"),
        ("Early", "Complement"),
        ("S100", "Complement"),
    ]
    k = pd.concat(
        [(cross[j] - cross[k]).to_frame("change").assign(pair=j + " vs " + k) for j, k in contrasts]
    ).reset_index()
    test(k, ["src", "study", "pair"], "change", "shiftDiff")
    u = (
        t[t.src.str.startswith("Skin")]
        .pivot(index=["src", "donor", "signal"], columns="group", values="delta")
        .dropna(subset=["lesion", "reference"])
        .reset_index()
    )
    u["change"] = u.lesion - u.reference
    save(u, "paired")
    test(u, ["signal"], "change", "lesion")
    test(u, ["src", "signal"], "change", "skinSeries")
    # Partial correlations estimated inside the epithelial and fibroblast marker background.
    p = localread("assoc")
    p = p[p.group.isin(["lesion", "disease"])]
    w = (
        p.groupby(["src", "study", "donor", "model", "anchor", "target"])
        .fisher.mean()
        .reset_index()
    )
    save(w, "r_units")
    test(w, ["src", "study", "model", "anchor", "target"], "fisher", "associations", True)
    w = w[w.model.eq("Adjusted")].copy()

    def contrasts(w, ident, name):
        y = w.pivot(index=ident, columns="target", values="fisher").reset_index()
        k = pd.concat(
            [
                y.assign(pair=s + " vs Complement", change=y[s] - y.Complement)
                for s in ["Early", "S100trim"]
            ]
        ).dropna(subset=["change"])
        test(k, [key for key in ident if key != "donor"] + ["pair"], "change", name)

    contrasts(w, ["src", "study", "donor", "anchor"], "bySource")
    test(w, ["anchor", "target"], "fisher", "averageR", True)
    contrasts(w, ["donor", "anchor"], "averageDiff")
    assert w[["src", "donor"]].drop_duplicates().donor.is_unique
    # Paired q values for the two skin programs in the original S35 family.
    for f in ["pairedSkin", "affectedMixing", "caseCoherence", "pairs", "cells"]:
        save(read(S35 / "public" / (f + ".tsv")), "prior" + f[0].upper() + f[1:], U)
    genes = []
    for role, q in [("Projection", Proj | {"Local4": " ".join(Xgenes)}), ("Marker", markers)]:
        for key, line in q.items():
            for symbol in line.split():
                genes.append(
                    dict(
                        role=role,
                        signal=key,
                        gene=symbol,
                        grids=1,
                        colon_kidney=int(symbol in gs) if role == "Projection" else "",
                    )
                )
    save(pd.DataFrame(genes), "genes", U)
    for f in U.glob("*.tsv"):
        assert f.stat().st_size < 2e6 and not {"sec", "unit", "donor", "field"}.intersection(
            read(f).columns
        )


if __name__ == "__main__":
    run()
