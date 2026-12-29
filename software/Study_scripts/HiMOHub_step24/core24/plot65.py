from graphics import *
from statsmodels.stats.proportion import proportion_confint

p = Page("S65", 232)
h = read("follow_counts")
ages = ["Previously active", "Always quiet"]
for i, (study, lab) in enumerate(
    zip(
        ["GSE100833", "GSE112366", "GSE139179"],
        ["Week 6 to week 22", "Week 8 to M44", "Week 26 to week 52"],
    )
):
    a = p.panel("ABC"[i], (i * 61, 0, 61, 57), study, (14, 13, 4, 9))
    z = h[h.study.eq(study) & (h.next_week != 106)].set_index("history").loc[ages]
    a.text(0.5, 1.04, lab, transform=a.transAxes, ha="center")
    for j, t in enumerate(z.itertuples()):
        color = [RED, BLUE][j]
        hi = t.events / t.segments
        a.bar(j, t.events * 100 / t.segments, color=color, width=0.58)
        a.text(j, hi * 100 + 3, f"{t.events}/{t.segments}", ha="center")
    a.set_xticks([0, 1], ["Prior", "None"])
    a.set_xlim(-0.56, 1.56)
    a.set_ylabel("Active sites (%)")
    a.set_ylim(0, 66)
    a.set_yticks([0, 15, 30, 45, 60])
a = p.panel("D", (0, 57, 71, 70), "Prior activity at the same site", (21, 10, 4, 12))
v = read("tx_history")
u = v.query("term=='History'")
t = read("history").query('adjustment=="Study and ileum"')
z = pd.concat([t, u])
forest(
    a,
    z,
    ["All", "Other two", "GSE100833", "All", "Drug trials", "Other two"],
    [TEAL] * 3 + [BLUE] * 3,
    "Difference (pp)",
    [0, 3],
)
a.axhline(2.5, c="k", lw=0.6)
a = p.panel("E", (71, 57, 52, 70), "Within patients", (14, 11, 4, 9))
k = pd.read_pickle(Q / "follow.pkl")
w = k.dropna(subset=["prior"]).groupby(["key", "prior"]).event.mean().unstack().dropna() * 100
for j, r in enumerate(w.values):
    x = (j - (len(w) - 1) / 2) * 0.033
    a.plot([x, x + 1], r, "o-", c=RED if r[1] > r[0] else BLUE, lw=0.95, ms=3.1, alpha=0.83)
a.set_ylim(-8, 125)
a.set_xlim(-0.35, 1.35)
a.set_xticks([0, 1], ["None", "Prior"])
a.set_ylabel("Active sites (%)")
a.set_yticks([0, 25, 50, 75, 100])
a.text(0.5, 0.98, "P = 0.125", transform=a.transAxes, ha="center", va="top")
a = p.panel("F", (123, 57, 60, 70), "Week 106 follow-up", (13, 12, 4, 11))
for j, wk in enumerate([26, 52]):
    z = h[(h.next_week == 106) & (h.index_week == wk)].set_index("history").loc[["All", *ages]]
    for i, t in enumerate(z.itertuples()):
        x = j + (i - 1) * 0.26
        a.bar(
            x,
            t.events * 100 / t.segments,
            width=0.23,
            color=[PURPLE, RED, BLUE][i],
            label=["All", "Prior", "None"][i] if j == 0 else None,
        )
        a.text(x, t.events * 100 / t.segments + 2, f"{t.events}/{t.segments}", ha="center")
a.set_xticks([0, 1], ["From W26", "From W52"])
a.set_ylim(0, 90)
a.set_ylabel("Active sites (%)")
a.legend(loc="upper right", handlelength=0.8, labelspacing=0.22)
a = p.panel(
    "G", (0, 127, 100, 105), "RNA at an inactive site and later involvement", (36, 10, 6, 13)
)
terms = [
    "Junctions",
    "Adhesion",
    "CXCL9/10",
    "Endothelium",
    "Mediators",
    "Secretory",
    "Myeloid stress",
    "Injury",
    "Complement",
    "Residency",
    "Type 17",
    *gaps,
]
labels = terms[:11] + ["Junctions − adhesion", "Junctions − CXCL", "Residency − T17", "C1Q − CXCL"]
z = v.query("scope=='All' and feature=='marker'").set_index("term").loc[terms]
forest(a, z, labels, [BLUE] * 11 + [TEAL] * 4, "Risk difference per unit (pp)")
a.axhline(10.5, c="black", lw=0.6)
a = p.panel("H", (100, 127, 83, 105), "Activity history and RNA scores", (25, 18, 5, 23))
z = v.query("feature=='marker'").copy()
z["row"] = z.term
z["col"] = z.scope
im = dots(
    a,
    z,
    ["All", "Drug trials", "Additional studies"],
    terms,
    ["All", "Drug trials", "Other two"],
    terms[:11] + ["J − A", "J − CXCL", "Res. − T17", "C1Q − C"],
    30,
    30,
)
cb(p, im, (137, 135, 29, 2.5), 30, "Risk (pp)")
done(p)
