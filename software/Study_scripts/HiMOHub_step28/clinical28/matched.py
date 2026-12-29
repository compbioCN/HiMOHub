from validate import *


def run():
    sc = pd.read_pickle(P / "models.pkl")["Full"][0]
    sc["SESCD"] = pd.to_numeric(sc.ibdsescd_totalsescd)
    t = sc[sc.nancy.notna()].copy()
    assert t.endoremiss.eq(1).equals(
        (t.dx.eq("UC") & t.Mayo.eq(0)) | (t.dx.eq("CD") & t.SESCD.lt(3))
    )
    assert t.groupby("pid").SESCD.nunique().max() <= 1
    assert (t.groupby("pid").Blood.nunique() <= 1).all()
    assert (t.groupby("pid").max_nancy.nunique() <= 1).all()
    assert set(t.typere) == {"I", "NonI"}
    print(
        "Participants with any gross I site among endoscopic remission",
        sc.query('endoremiss==1 and typere=="I"').pid.nunique(),
    )
    print("... among graded", t.query('endoremiss==1 and typere=="I"').pid.nunique())
    ok = sc[sc.typere.eq("I")].pid.unique()
    strata = [
        ("By diagnosis", t, "Nancy ≥ 2"),
        ("Study thresholds", t, "UC Nancy > 0, CD GHAS > 0"),
        ("NonI sites", t[t.typere.eq("NonI")], "Nancy ≥ 2"),
        ("All sites NonI", t[~t.pid.isin(ok)], "Nancy ≥ 2"),
        ("Score zero", t[t.SESCD.eq(0) | t.Mayo.eq(0)], "Nancy ≥ 2"),
        ("Registry maximum", t, "Registry Nancy ≥ 2"),
        ("Mean RNA", t, "Nancy ≥ 2"),
    ]
    rows = []
    levels = []
    counts = []
    for f, h, cut in strata:
        qq = h.groupby("pid")
        p = qq[
            ["Marker", "Blood", "nancy", "ghas_sum7", "endoremiss", "max_nancy", "dx", "Mayo"]
        ].max()
        if f == "Mean RNA":
            p["Marker"] = qq.Marker.mean()
        p["active"] = p.nancy.ge(2)
        if f == "Study thresholds":
            p["active"] = np.where(p.dx == "UC", p.nancy.gt(0), p.ghas_sum7.gt(0))
        if f == "Registry maximum":
            p["active"] = p.max_nancy.ge(2)
        for sc, w in [("All", p), ("Remission", p[p.endoremiss.eq(1)])]:
            if f == "Score zero" and sc == "All":
                continue
            for dx in (
                ["UC", "CD"]
                if f == "By diagnosis"
                else (["IBD", "UC", "CD"] if f == "Study thresholds" else ["IBD"])
            ):
                v = w if dx == "IBD" else w[w.dx.eq(dx)]
                r = v.dropna(subset=["Blood"])
                counts.append([f, cut, sc, dx, len(v), v.active.sum(), len(r), r.active.sum()])
                y = r.active.to_numpy()
                if min(y.sum(), (~y).sum()) < 5:
                    continue
                x, S = auc(y, r[["Marker", "Blood"]])
                b = x[0] - x[1]
                se = np.sqrt(S[0, 0] + S[1, 1] - 2 * S[1, 0])
                ci = stats.norm.ppf(0.975) * se
                sv = [f, cut, sc, dx, len(r), y.sum()]
                rows.append([*sv, *x, b, b - ci, b + ci, 2 * stats.norm.sf(abs(b / se))])
                for j, label in enumerate(["Tissue", "Blood"]):
                    ci = stats.norm.ppf(0.975) * np.sqrt(S[j, j])
                    levels.append([*sv, label, x[j], max(0, x[j] - ci), min(1, x[j] + ci)])
    head = "test cutoff scope diagnosis people active "
    score = pd.DataFrame(rows, columns=(head + "tissue blood gain lo hi p").split())
    score["q"] = stats.false_discovery_control(score.p)
    save(score, "matched")
    save(pd.DataFrame(levels, columns=(head + "source auc lo hi").split()), "matched_auc")
    save(pd.DataFrame(counts, columns=(head + "paired paired_active").split()), "matched_n")
    print(score.drop(columns=["cutoff"]).round(5).to_string(index=False))


if __name__ == "__main__":
    run()
