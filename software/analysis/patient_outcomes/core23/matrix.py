"""Contrasts of inflammatory mediators and matrix genes across paired biopsies."""

from data import *
from clinical22.measure import scope, dx, tag, visits, pair, diff
from itertools import combinations


def write(d, stem, groups=None):
    if groups:
        d["q"] = d.groupby(groups).p.transform(st.false_discovery_control)
    d.to_csv(O / ("Matrix23_" + stem + ".tsv"), sep="\t", float_format="%.10g", index=False)
    return d


def outs(k):
    return {"study": "GSE" + k, "organ": scope(k), "disease": dx(k)}


def prep():
    d = {}
    for src0 in ["serial", "other"]:
        y, t = pd.read_pickle(Q / (src0 + ".pkl"))
        for k, v in t.items():
            if scope(k) in ("Fat", "Nose"):
                continue
            if src0 == "serial":
                v = v.rename(columns={"week": "visit"})
                v["site"] = "Skin"
                v.loc[v.arm.ne("Placebo"), "arm"] = "Active"
            c = y[k].loc[v.index].copy()
            base = c.loc[v.visit == 0]
            c = c.loc[:, base.std(ddof=0).gt(0.05) & c.notna().all()]
            d[k] = (v, c)
    return d


def run():
    t = prep()
    assert len(t) == 15
    common = set.intersection(*[set(y) for v, y in t.values()])
    sets = {"Matrix": genes["Stroma"], "Mediators": genes["Fibroblast"]}
    maps = []
    rows = []
    arms = []
    keep = {}
    regional = []
    cg = []
    for key in ["Available", "Common"]:
        for k, (v, y) in t.items():
            w = visits.get(k, 16 if dx(k) == "AD" else 12)
            base = y.loc[v.visit == 0]
            h = (y - base.mean()) / base.std(ddof=0)
            u = v.copy()
            for term, gl in sets.items():
                g = [j for j in gl if j in y and (key == "Available" or j in common)]
                maps.append({**outs(k), "panel": key, "marker": term, "genes": "|".join(g)})
                assert len(g) >= 3
                z0 = h[g].mean(1)
                a = z0.loc[v.visit == 0]
                u[term] = (z0 - a.mean()) / a.std(ddof=0)
                if key == "Common":
                    for j in g:
                        u[j] = h[j]
            u["Difference"] = u.Matrix - u.Mediators
            terms = list(sets) + ["Difference"]

            def changes(arm, ref=False):
                a, b = pair(k, u, w, arm=arm, ref=ref)
                cols = terms + (
                    [j for g in sets.values() for j in g if j in common] if key == "Common" else []
                )
                return (b[cols] - a[cols]).groupby("who").mean()

            a = changes("Active")
            keep[key, k, "Active"] = a
            p = None
            if "Placebo" in u.arm.values:
                p = changes("Placebo")
                keep[key, k, "Placebo"] = p
            for term in a:
                if term in terms:
                    rows.append(
                        ["GSE" + k, scope(k), dx(k), tag(k)["visit"], key, term, *test(a[term])]
                    )
                    if p is not None:
                        arms.append(
                            {
                                **outs(k),
                                "panel": key,
                                "marker": term,
                                "active": len(a),
                                "placebo": len(p),
                                **diff(a[term], p[term]),
                            }
                        )
                else:
                    cg.append(["GSE" + k, scope(k), term, *test(a[term])])
            if scope(k) == "Skin":
                pre = u[u.arm.eq("Active") & u.ref & (u.visit == 0)].set_index("who")[terms]
                lo = u[u.arm.eq("Active") & ~u.ref & (u.visit == 0)].set_index("who")[terms]
                end = u[u.arm.eq("Active") & ~u.ref & (u.visit == w)].set_index("who")[terms]
                nl = u[u.arm.eq("Active") & u.ref & (u.visit == w)].set_index("who")[terms]
                for state, comp in [
                    ("Initial", lo - pre),
                    ("Late vs baseline NL", end - pre),
                    ("Late vs same visit NL", end - nl),
                ]:
                    z0 = comp.reindex(a.index).dropna()
                    if len(z0) < 5:
                        continue
                    for term in terms:
                        regional.append(["GSE" + k, key, term, state, *test(z0[term])])
    pd.to_pickle(keep, Q / "matrix.pkl")
    labels = ["people", "higher", "beta", "lo", "hi", "p"]
    s = write(
        pd.DataFrame(rows, columns=["study", "organ", "dx", "visit", "panel", "marker"] + labels),
        "studies",
        ["panel"],
    )
    v = write(pd.DataFrame(arms), "arms", ["panel"])
    r = write(
        pd.DataFrame(regional, columns=["study", "panel", "marker", "reference"] + labels),
        "skin",
        ["panel", "reference"],
    )
    write(pd.DataFrame(maps), "genes")
    c = write(pd.DataFrame(cg, columns=["study", "organ", "gene"] + labels), "by_gene", ["organ"])
    summary = []
    for label, df in [("Paired", s), ("Placebo", v.rename(columns={"n": "people"}))]:
        for (panel, term), a in df.groupby(["panel", "marker"]):
            for tissue, t0 in [("All", a), *a.groupby("organ")]:
                if len(t0) < 3:
                    continue
                summary.append([label, panel, term, tissue, t0.people.sum(), *test(t0.beta)])
    for (panel, term, state), a in r.groupby(["panel", "marker", "reference"]):
        summary.append([state, panel, term, "Skin", a.people.sum(), *test(a.beta)])
    h = write(
        pd.DataFrame(
            summary, columns="model panel marker organ people studies positive beta lo hi p".split()
        ),
        "pooled",
        ["model", "panel"],
    )
    print(h[h.panel.eq("Common")].round(4).to_string(index=False))
    ar = []
    for j, a in c.groupby("gene"):
        for o, t0 in [("All", a), *a.groupby("organ")]:
            ar.append([o, j, t0.people.sum(), *test(t0.beta)])
    gg = write(
        pd.DataFrame(ar, columns="organ gene people studies positive beta lo hi p".split()),
        "single",
        ["organ"],
    )
    print(gg.query("organ=='All'").round(4).to_string(index=False))


if __name__ == "__main__":
    run()
