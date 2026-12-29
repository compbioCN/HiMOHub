"""All tests use one estimate per specimen record or paired donor, never cells as replicates."""

from niche import *


def estimate(a, b=None):
    a = np.asarray(pd.Series(a).dropna())
    n = len(a)
    if n < 3:
        return {}
    if b is None:
        se = stats.sem(a)
        effect = a.mean()
        df = n - 1
        nv = 0
    else:
        b = np.asarray(pd.Series(b).dropna())
        nv = len(b)
        if nv < 3:
            return {}
        effect = a.mean() - b.mean()
        u, v = a.var(ddof=1) / n, b.var(ddof=1) / nv
        se = np.sqrt(u + v)
        df = (u + v) ** 2 / (u**2 / (n - 1) + v**2 / (nv - 1))
    if se == 0 or not np.isfinite(se):
        return {}
    ci = stats.t.interval(0.95, df, loc=effect, scale=se)
    return dict(
        n=n, n_ref=nv, effect=effect, low=ci[0], high=ci[1], p=2 * stats.t.sf(abs(effect / se), df)
    )


def test(x, keys, y, fn, mode="one", persist=True):
    rows = []
    for key, f in x.groupby(keys):
        if mode == "disease":
            a = f.loc[~f.dx.isin(["Ctrl", "HC"]), y]
            b = f.loc[f.dx.isin(["Ctrl", "HC"]), y]
            z = estimate(a, b)
        else:
            z = estimate(f[y])
        if z:
            rows.append({**dict(zip(keys, key)), **z})
    q = pd.DataFrame(rows)
    if not len(q):
        return
    q["q"] = stats.false_discovery_control(q.p)
    if persist:
        save(q, fn, U)
    return q


def go():
    geo = read(I / "geometry.tsv")
    a = read(I / "activity.tsv")
    g = read(I / "features.tsv")
    keys = ["organ", "center", "zone"]
    test(geo, keys, "log2oe", "mixing")
    keys = ["organ", "center", "signal"]
    test(a, keys, "effect", "effects")
    test(g, keys, "effect", "geneEffects")
    test(a, keys, "effect", "caseProgram", "disease")
    proxy = geo[geo.zone.eq("Interface")].melt(
        ["organ", "unit", "dx", "center"], ["observed_pct", "log2oe"], var_name="signal"
    )
    test(proxy, keys, "value", "caseMixing", "disease")
    test(
        proxy.query('dx not in ["Ctrl","HC"] and signal=="log2oe"'), keys, "value", "affectedMixing"
    )
    test(a.query('dx not in ["Ctrl","HC"]'), keys, "effect", "affectedProgram")
    h = read(I / "scope.tsv")
    scope = (
        h.groupby(["organ", "dx"])
        .agg(units=("unit", "size"), **{k: (k, "sum") for k in h.columns[3:]})
        .reset_index()
    )
    save(scope, "cells", U)
    z = read(I / "spot_geometry.tsv")
    t = read(I / "spot_activity.tsv")
    w = t.groupby(["src", "study", "group", "donor", "signal"]).effect.mean().reset_index()
    u = z.groupby(["src", "study", "group", "donor"]).log2oe.mean().reset_index()
    aff = w[w.group.isin(["lesion", "disease"])]
    test(aff, ["src", "study", "signal"], "effect", "regions")
    test(u[u.group.isin(["lesion", "disease"])], ["src", "study"], "log2oe", "regionMixing")
    skin = (
        w[w.src.str.startswith("Skin")]
        .pivot(index=["src", "donor", "signal"], columns="group", values="effect")
        .dropna(subset=["lesion", "reference"])
        .reset_index()
    )
    skin["diff"] = skin.lesion - skin.reference
    save(skin, "paired")
    test(skin, ["signal"], "diff", "pairedSkin")
    test(skin, ["src", "signal"], "diff", "pairedByStudy")
    test(
        skin.melt(["src", "donor", "signal"], ["lesion", "reference"], var_name="group"),
        ["group", "signal"],
        "value",
        "skin",
    )
    test(
        w[w.src.eq("Lung")].assign(dx=lambda a: np.where(a.group.eq("healthy"), "Ctrl", "COPD")),
        ["signal"],
        "effect",
        "lung",
        "disease",
    )
    scope = read(I / "spot_scope.tsv").merge(z[["sec", "n_joint", "n_ref"]], on="sec", how="left")
    v = (
        scope.groupby(["src", "study", "group"])
        .agg(
            sections=("sec", "size"),
            spots=("spots", "sum"),
            qualified=("n_joint", "count"),
            joint=("n_joint", "sum"),
            reference=("n_ref", "sum"),
        )
        .reset_index()
    )
    save(v, "grids", U)
    test(read(I / "split.tsv"), ["organ", "signal"], "r", "split")
    h = read(I / "disjoint.tsv")
    test(h, ["organ", "signal"], "mean_r", "disjoint")
    test(h, ["organ", "signal"], "mean_r", "caseDisjoint", "disease")
    h = read(I / "coherence.tsv")
    test(h, ["organ", "signal"], "mean_r", "coherence")
    test(h.query('dx not in ["HC","Ctrl"]'), ["organ", "signal"], "mean_r", "affectedCoherence")
    test(h, ["organ", "signal"], "mean_r", "caseCoherence", "disease")
    x = pd.read_pickle(K / "renal_cells.pkl.gz").groupby("unit")[["batch", "slide"]].first()
    r = h[h.organ.eq("Kidney")].merge(x, on="unit", validate="many_to_one")
    test(r[r.batch.astype(int) == 0], ["organ", "signal"], "mean_r", "renalBatch", "disease")
    z = r.groupby(["slide", "signal", "dx"]).mean_r.mean().unstack().dropna().reset_index()
    z["effect"] = z.LN - z.Ctrl
    test(z, ["signal"], "effect", "renalSlides")
    h = h.melt(["organ", "unit", "dx", "anchors", "signal"], h.columns[6:], var_name="pair")
    test(h, ["organ", "signal", "pair"], "value", "pairs")
    test(h.query('dx not in ["HC","Ctrl"]'), ["organ", "signal", "pair"], "value", "affectedPairs")
    test(h, ["organ", "signal", "pair"], "value", "casePairs", "disease")
    for f in U.glob("*.tsv"):
        assert f.stat().st_size < 2e6 and not {"unit", "donor", "sec", "field"}.intersection(
            read(f).columns
        )


if __name__ == "__main__":
    go()
