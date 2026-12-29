"""Additional cross-tissue test. How much of the transferred contrast co-varies with the two indices?"""

from transfer import *


def run():
    terms = pd.read_table(O / "Axis26_cross_weights.tsv")
    h = pd.read_pickle(Q / "bowel.pkl")
    d = pd.read_pickle(W / "history25/private/joint.pkl")[0]
    dat = pd.read_pickle(W / "epith26/private/pairs.pkl")[-1]
    L = pd.read_pickle(Q / "model.pkl")[0]
    arms, info, allv = pd.read_pickle(Q / "paired.pkl")
    ref = terms.query("origin=='Gut'")

    def score(x, org):
        r = terms[terms.origin == org]
        return x[r[r.direction == "Higher"].gene].mean(axis=1) - x[
            r[r.direction == "Lower"].gene
        ].mean(axis=1)

    g = d[d.visit == "Index"].copy()
    g["transfer"] = score(g, "Skin")
    y = h.query("resolved==1").merge(
        g[["pid", "site", "transfer"]], on=["pid", "site"], validate="1:1"
    )
    assert len(y) == 219
    rows = []
    s = []
    for name, c in [("Observed", []), ("Axes", axes), ("Axes and injury", axes + ["Injury"])]:
        for marker in ["transfer", "Gland"]:
            rows.append(
                dict(
                    tissue="Gut",
                    marker=marker,
                    condition=name,
                    **estimate(y, marker, "prior", ["ind"] + c),
                )
            )
    for c in ["201827", "130588", "140684"]:
        d = dat[c, "Active"]
        comp = d["Follow-up"]
        x = allv[c]
        a = x[(x.visit == visits.get(c, 12 if c == "201827" else 16)) & x.arm.eq("Active")].copy()
        x = a.set_index("who")
        t = project(x[~x.ref].loc[comp.index], L["Skin"]) - project(
            x[x.ref].loc[comp.index], L["Skin"]
        )
        t["transfer"] = score(comp, "Gut")
        t["Defense"] = comp["Epidermal defense"]
        t["Keratins"] = comp["Reactive keratins"]
        t["study"] = c
        s.append(t)
    u = pd.concat(s, ignore_index=True)
    assert len(u) == 55
    # Estimate adjusted mean over observed study mix with both patient-specific site gaps fixed at zero.
    for name, c in [("Observed", []), ("Axes", axes), ("Axes and keratins", axes + ["Keratins"])]:
        for marker in ["transfer", "Defense"]:
            base = pd.get_dummies(u.study, dtype=float, drop_first=True)
            base -= base.mean()
            X = sm.add_constant(pd.concat([base, u[c]], axis=1))
            z = sm.OLS(u[marker], X).fit(cov_type="HC3", use_t=True)
            lo, hi = z.conf_int().loc["const"]
            rows.append(
                dict(
                    tissue="Skin",
                    marker=marker,
                    condition=name,
                    people=55,
                    sites=55,
                    beta=z.params["const"],
                    lo=lo,
                    hi=hi,
                    p=z.pvalues["const"],
                )
            )
    pd.to_pickle((u, y), Q / "interpret.pkl")
    a = save(rows, "cross_adjusted", "tissue")
    print(a.round(4).to_string(index=False))
    q = dat["201827", "Long"]
    r = []
    for ep in ["Baseline", "Follow-up", "Week 52", "Gap change", "Late change", "Week 52 change"]:
        b = q[ep]
        for marker, y in [
            ("Intestinal signature", score(b, "Gut")),
            ("Epidermal defense", b["Epidermal defense"]),
            ("Reactive keratins", b["Reactive keratins"]),
        ]:
            r.append(dict(study="GSE201827", people=len(b), visit=ep, measure=marker, **summary(y)))
    df = save(r, "cross_long")
    print(df[df.measure == "Intestinal signature"].round(4).to_string(index=False))
    # Preserve all participant scores privately.


if __name__ == "__main__":
    run()
