from art import *

p = Page("S58", 241)


def r(key):
    return read("Recall23_" + key)


g = r("serial_changes")
g = g[g.start.eq(0) & g.end.eq(g.groupby("study").end.transform("max"))]
v = r("serial_phases")
f = v[(v.lhs == "Late") & (v.rhs == "Baseline")]
cols = [
    "Skin stress",
    "S100",
    "Fibroblast",
    "IFN",
    "CXCL",
    "T17",
    "Residency",
    "Effector",
    "T cells",
    "MNP",
    "C1Q",
    "Stroma",
]
alias = {"Fibroblast": "Mediators", "Stroma": "Matrix", "CXCL": "CXCL9/10", "T17": "Type 17"}
c = [alias.get(i, i) for i in cols]
rows = g.sort_values("dx", ascending=False).study.unique()
a = p.panel("A", (0, 0, 105, 85), "Lesional skin during treatment", (21, 17, 3, 22))
heat(p, a, g.replace({"marker": alias}), "marker", c, rows, (39, 7, 31, 2.8), 2, (5, 9, 11), (5,))
f = f.set_index("marker").loc[cols]
a = p.panel("B", (105, 0, 78, 85), "Last visit vs baseline", (23, 10, 5, 12))
forest(a, f, c, [TEAL if t in ["Stroma", "Residency"] else BLUE for t in cols], "Mean change (SD)")
a = p.panel("C", (0, 85, 62, 57), "Skin RNA trajectories", (13, 9, 5, 10))
sets = pd.read_pickle(Q / "phases.pkl")
a.axhline(0, lw=0.75, color="black", ls=":")
for i, (term, color) in enumerate([("Residency", TEAL), ("T17", RED)]):
    m = []
    for t in sets.values():
        if "T17" not in t:
            continue
        x = t.groupby("week")[term].mean().values
        x = x - x[0]
        m.append(x)
        a.plot(range(3), x, c=color, alpha=0.3, lw=0.75)
    a.plot(range(3), np.mean(m, axis=0), "-o", c=color, lw=1.8, label=alias.get(term, term))
a.set_xticks(range(3), ["Start", "Interim", "Last"])
a.set_xlim(-0.2, 2.2)
a.set_ylim(-1.95, 0.26)
a.set_ylabel("Change (SD)")
a.legend(loc="lower left", handlelength=1)
a = p.panel("D", (62, 85, 67, 57), "Type 17 minus residency", (21, 9, 4, 12))
s = g[g.marker == "T17 minus residency"]
j = v[v.marker.eq("T17 minus residency")]
u = pd.concat([s, j[j.lhs.eq("Late") & j.rhs.eq("Baseline")]])
forest(a, u, [*s.study, "Pooled"], [BLUE] * 6 + [RED], "Gap in change (SD)", [6])
a = p.panel("E", (129, 85, 54, 57), "Gap by interval", (14, 11, 4, 13))
a.axhline(0, ls=":", c="k", lw=0.8)
for i, z in enumerate(j.iloc[[0, 1, 2]].itertuples()):
    a.plot([i, i], [z.lo, z.hi], c=PURPLE)
    a.plot(i, z.beta, "o", mfc=PURPLE if z.q < 0.05 else "white", mec=PURPLE, ms=5)
    a.text(i, z.hi + 0.19, "%.3f" % z.q, ha="center")
a.text(0.03, 0.97, "q", transform=a.transAxes, va="top")
a.set_ylim(-1.33, 1.1)
a.set_xlim(-0.55, 2.55)
a.set_xticks(range(3), ["First", "Next", "Total"])
a.set_ylabel("Gap (SD)")
skin = pd.read_pickle(Q / "skin.pkl")
h = r("skin")
for i, k in enumerate(["T17", "Residency", "IFN", "Skin stress"]):
    a = p.panel(
        "FGHI"[i], (i * 45.75, 142, 45.75, 47), alias.get(k, k), (12 if not i else 9, 12, 4, 8)
    )
    b = skin["30768"][k].unstack()[["LS", "W12", "Relapse"]]
    for co, (_, d) in zip([RED, TEAL, PURPLE, BLUE], b.iterrows()):
        a.plot(range(3), d.values, "-o", color=co, lw=1)
    pp = h[(h.lhs == "Relapse") & (h.rhs == "W12") & (h.score == k)].p.iloc[0]
    a.text(0.56, 1.05, "P = %.3f" % pp, transform=a.transAxes, ha="center")
    a.margins(0.19, 0.09)
    a.set_xticks(range(3), ["Start", "W12", "Flare"])
    a.yaxis.set_major_locator(MaxNLocator(4))
    if i == 0:
        a.set_ylabel("RNA (log2)")
for i, (cohort, stage, title) in enumerate(
    [
        ("248121", "Recurrent", "T cells at recurrence"),
        ("229605", "H0 RES", "Resolved epidermis"),
        ("229605", "OKT RES", "Response contrast"),
    ]
):
    a = p.panel("JKL"[i], (61 * i, 189, 61, 52), title, (20, 9, 4, 12))
    names = ["T17", "Residency", "IFN", "Effector"] + (["CXCL", "Skin stress"] if i else [])
    t = h[h.lhs == stage].set_index("score").loc[[("" if i else "T ") + j for j in names]]
    forest(
        a,
        t,
        [alias.get(j, j) for j in names],
        [PURPLE if i else TEAL] * len(t),
        "Difference (log2)",
    )
done(p)
