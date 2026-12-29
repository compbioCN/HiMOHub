"""Is a signed immune balance associated with regional or future involvement at matched intensity?"""

from clinical import *
from validate import join

T = pd.read_pickle(Q / "transfer.pkl")
g = pd.read_pickle(Q / "gut_scores.pkl")
g["who"] = g.pid
g["site"] = g.tissue
g["active"] = g.injury / 100
g["visit"] = g.visit_key


def series():
    yield "IBDome", "Injury", g, ["age", "female", "resected", "Berlin", "uc"]
    for u in T:
        for w in sorted(u.week.unique()):
            x = u[u.week == 0].copy() if w == 0 else join(u, w)
            x["visit"] = x.who
            x["uc"] = x.dx.eq("UC").astype(int)
            if w > 0:
                x["initial"] = x.active
                x["active"] = x.active_later
            yield (
                x.study.iat[0],
                ["Baseline", "Post"][int(w)] if w < 2 else "Week " + str(w),
                x,
                ["uc"] + (["initial"] if w > 0 else []),
            )


if __name__ == "__main__":
    rows = []
    for name, timing, t, cov in series():
        t = t.copy().reset_index(drop=True)
        t.active = 100 * t.active.astype(float)
        site = pd.get_dummies(t.site, dtype=float, drop_first=True, prefix="site")
        t = t.join(site)
        cov = list(site) + cov
        t["Interaction"] = t.Intensity * t.Balance
        for kk, terms in [
            ("Additive", marker),
            ("Interaction", marker + ["Interaction"]),
            ("Two families", marker + ["IL4I1 / IDO1", "Immunoglobulin"]),
        ]:
            for s, v in [
                ("Overall", t),
                ("Within", t[t.groupby("visit").who.transform("size") > 1].copy()),
            ]:
                if s == "Within":
                    cols = ["active"] + terms + cov
                    v[cols] = v[cols].astype(float) - v.groupby("visit")[cols].transform("mean")
                x = v[terms].values
                keep = []
                for k in cov:
                    xx = np.c_[np.ones(len(v)), x, v[keep]]
                    if np.linalg.matrix_rank(np.c_[xx, v[k]]) > xx.shape[1]:
                        keep.append(k)
                for r in fit(
                    v,
                    "active",
                    terms,
                    keep,
                    cluster="who",
                    weights=1 / v.groupby("who").who.transform("size"),
                ):
                    if kk == "Interaction" and r["variable"] != "Interaction":
                        continue
                    rows.append(dict(study=name, endpoint=timing, level=s, model=kk, **r))
    e = pd.DataFrame(rows)
    e["q"] = e.groupby("model").p.transform(st.false_discovery_control)
    out(e, "Context_effects")
    print(
        e[(e.variable == "Interaction") | (e.q.lt(0.05) & (e.variable != "Intensity"))]
        .round(4)
        .to_string(index=False)
    )
