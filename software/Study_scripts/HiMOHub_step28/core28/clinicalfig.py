from draw import *


def f87():
    p = Page("S87", 232)
    r = tab("injury").query("dx=='Both'")
    for j, (k, n) in enumerate([("IBDome", 50), ("MSCCR", 451)]):
        a = p.panel(
            "AB"[j], (j * 91.5, 0, 91.5, 65), f"{k}   Local histology ({n})", (24, 10, 20, 13)
        )
        g = r[r.study == k].set_index("axis").loc[axis]
        a.axvline(0, c="k", ls=":", lw=0.6)
        stem(a)
        forest(a, g, [TEAL, PURPLE][j])
        for i, w in enumerate(g.q):
            a.text(1.03, i, qlab(w), va="center", transform=a.get_yaxis_transform())
        a.set(
            yticks=range(6),
            yticklabels=short,
            xlim=[(-0.3, 4.6), (-1, 2.5)][j],
            ylim=(5.6, -0.5),
            xlabel="Within-patient slope",
        )
    r = tab("blood").query("dx=='Both'")
    t, m, X, Y, blood = pd.read_pickle(Q / "bridge.pkl")
    d = m.dropna(subset="nancy").join(Y)
    w = d.groupby("pid")[axis].mean()
    ids = w.index.intersection(blood.index)
    assert len(ids) == 472
    a = p.panel("C", (0, 65, 75, 83), "Blood and gut RNA", (24, 11, 5, 25))
    h = r.pivot(index="tissue_axis", columns="blood_axis", values="rho").loc[axis, axis]
    q = r.pivot(index="tissue_axis", columns="blood_axis", values="q").loc[axis, axis].values
    a.pcolormesh(h, cmap=cm, vmin=-0.25, vmax=0.25)
    box(a)
    a.set_xticks(np.arange(6) + 0.5, short, rotation=52, ha="right")
    a.set_yticks(np.arange(6) + 0.5, short)
    a.invert_yaxis()
    yy, xx = np.where(q < 0.05)
    a.scatter(xx + 0.5, yy + 0.5, s=13, ec="white", lw=0.45, c="k")
    bar(p, 50, 66, 18, cm, 0.25, "ρ")
    for i, name in enumerate(["IFN response", "Early stress"]):
        a = p.panel("DE"[i], (75 + 54 * i, 65, 54, 83), name, (13, 17, 4, 17))
        x, y = w.loc[ids, name].rank(pct=True), blood.loc[ids, name].rank(pct=True)
        a.scatter(x, y, s=6, alpha=0.6, c=[PURPLE, TEAL][i], lw=0)
        a.plot([0, 1], np.polyval(np.polyfit(x, y, 1), [0, 1]), lw=1.25, c="k")
        v = r[(r.tissue_axis == name) & (r.blood_axis == name)].iloc[0]
        assert np.isclose(x.corr(y), v.rho)
        caption(a, f"ρ = {v.rho:.3f}\n" + qlab(v.q))
        a.set(
            xlabel="Gut rank",
            ylabel="Blood rank",
            xlim=(-0.03, 1.03),
            ylim=(-0.03, 1.03),
            xticks=[0, 0.5, 1],
            yticks=[0, 0.5, 1],
        )
    a = p.panel("F", (0, 148, 88, 84), "IFN versus other responses", (24, 17, 5, 14))
    v = tab("bloodtests").query("first=='IFN response'")
    for j, name in enumerate(["Overall", "Adjusted"]):
        g = (
            v[v.model == name]
            .set_index("second")
            .loc[[axis[k] for k in [0, 2, 3, 4, 5]]]
            .rename(columns={"q_boot": "q"})
        )
        forest(a, g, [BLUE, RED][j], np.arange(5) + (j - 0.5) * 0.3, what="difference")
    stem(a)
    a.axvline(0, c="k", ls=":", lw=0.6)
    a.set(
        xlim=(-0.02, 0.51),
        yticks=range(5),
        yticklabels=[short[i] for i in [0, 2, 3, 4, 5]],
        ylim=(4.6, -0.6),
        xlabel="Difference in ρ",
    )
    key(a, ["Observed", "Adjusted"], [BLUE, RED])
    a = p.panel("G", (88, 148, 95, 84), "Paired blood and gut cohorts", (32, 17, 4, 14))
    v = tab("repeat")
    for j, name in enumerate(["IFN response", "Early stress"]):
        g = v[v.axis == name].rename(columns={"q_boot": "q"})
        forest(a, g, [PURPLE, TEAL][j], np.arange(6) + (j - 0.5) * 0.32, what="estimate")
    key(a, ["IFN", "Early stress"], [PURPLE, TEAL])
    stem(a)
    a.axvline(0, c="k", ls=":", lw=0.7)
    a.axhline(2.5, c="k", lw=0.6)
    a.set(
        xlim=(-0.55, 0.75),
        yticks=range(6),
        yticklabels=[
            "CD week 0",
            "CD week 6",
            "CD week 22",
            "IBDverse total",
            "T cells",
            "Monocytes / Mφ",
        ],
        ylim=(5.65, -0.65),
        xticks=[-0.4, 0, 0.4],
        xlabel="Spearman ρ",
    )
    save(p)


if __name__ == "__main__":
    f87()
