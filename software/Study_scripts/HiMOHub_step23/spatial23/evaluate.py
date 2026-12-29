from regions import *


def load(k):
    return pd.read_pickle(Q / f"{k}.pkl")


def stats1(x, corr=False):
    n = len(x)
    t = stats.ttest_1samp(x, 0)
    v = [np.mean(x), *t.confidence_interval()]
    if corr:
        v = np.tanh(v)
    return [n, *v, t.pvalue]


def finish(d, name):
    d = d[d.p.notna()].copy()
    d["q"] = stats.false_discovery_control(d.p)
    write(d, name)
    print(name, len(d))
    print(d.sort_values("p").head(13).round(4).to_string(index=False))
    return d


def summarize(t, keys, signal, corr, name):
    rows = []
    for key, b in t.groupby(keys):
        if len(b) < 3:
            continue
        rows.append([*key, *stats1(b[signal], corr)])
    return finish(pd.DataFrame(rows, columns=[*keys, "units", "effect", "lo", "hi", "p"]), name)


def check(d, keys, groups, name):
    u = d.pivot(index=keys, columns="organ", values=["units", "effect", "p"]).dropna()
    u.columns = ["_".join(i) for i in u.columns]
    same = np.abs(np.sign(u[["effect_" + k for k in groups]]).sum(axis=1)) == len(groups)
    u["p"] = np.where(same, u[["p_" + k for k in groups]].max(axis=1), 1.0)
    return finish(u.reset_index(), name)


def analyze():
    e = load("events")
    b = load("states")
    m = load("meta")
    s = (
        m.groupby(["organ", "dx", "term"])
        .agg(
            units=("record", "nunique"),
            total=("cells", "sum"),
            eligible=("eligible", "sum"),
            positive=("count", "sum"),
        )
        .reset_index()
    )
    write(s, "scope")
    c = (
        load("grid_meta")
        .groupby(["src", "study", "group"])
        .agg(
            units=("donor", "nunique"),
            sections=("sec", "nunique"),
            spots=("spots", "sum"),
            eligible=("eligible", "sum"),
        )
        .reset_index()
    )
    write(c, "grid_scope")
    gs = load("seg_genes")
    other = pd.DataFrame([["Grid", k, "|".join(t)] for k, t in markers.items()], columns=gs.columns)
    write(pd.concat([gs, other]), "genes")
    keys = ["first", "second"]
    for k, d, sig, corr in [
        ("proximity", e, "excess", False),
        ("edge", b[b.band == "Near"], "z", True),
    ]:
        f = summarize(d[d.group == "disease"], ["organ", *keys], sig, corr, k)
        check(f, keys, ["Colon", "Kidney"], k + "_shared")
        rows = []
        for v, t in d.groupby(["organ", *keys]):
            x = t.loc[t.group == "disease", sig]
            y = t.loc[t.group == "reference", sig]
            if min(len(x), len(y)) < 3:
                continue
            u = stats.ttest_ind(x, y, equal_var=False)
            rows.append(
                [*v, len(x), len(y), x.mean() - y.mean(), *u.confidence_interval(), u.pvalue]
            )
        finish(
            pd.DataFrame(rows, columns="organ first second n_case n_ref effect lo hi p".split()),
            k + "_disease",
        )
    h = load("grid_effects")
    idx = ["src", "donor", "group", "level", *keys]
    z = h.groupby([*idx, "band"]).z.mean().unstack().reset_index()
    z["gap"] = z.Near - z.Outer
    z.to_pickle(Q / "regional.pkl")
    t = z[z.group.isin(["lesion", "disease"])]
    for term in ["Near", "Outer", "gap"]:
        summarize(
            t.dropna(subset=[term]),
            ["src", "level", *keys],
            term,
            term != "gap",
            "regional_" + term.lower(),
        )
        summarize(
            t[t.src.isin(["Skin I", "Skin II"])].dropna(subset=[term]),
            ["level", *keys],
            term,
            term != "gap",
            "skin_" + term.lower(),
        )
    v = (
        z[z.src.str.startswith("Skin")]
        .pivot(index=[a for a in idx if a != "group"], columns="group", values="Near")
        .dropna(subset=["lesion", "reference"])
        .reset_index()
    )
    v["contrast"] = v.lesion - v.reference
    summarize(v, ["level", *keys], "contrast", False, "skin_lesion")


if __name__ == "__main__":
    analyze()
