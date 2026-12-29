from graphics import *


def r(k):
    return read(k, "Recovery24")


p = Page("F8", 243)
data = pd.read_pickle(Q / "details.pkl")
s = r("scores")
for i, (name, lab, ticks, col) in enumerate(
    [
        ("CCR6 T", "CCR6+ CD4 T", ["T17", "Resid."], LINE["T"]),
        ("C1Q macrophages", "C1Q macrophages", ["CXCL", "C1Q"], LINE["MonoMac"]),
        ("WNT2B fibroblasts", "WNT2B+ fibroblasts", ["Inflam.", "Niche"], LINE["Fibroblast"]),
    ]
):
    a = p.panel("ABC"[i], (i * 44, 0, 44, 54), lab, (14 if i == 0 else 8, 9, 4, 8))
    u = data["Local", name]
    q = s.query('scope=="Local" and subtype==@name and term=="Gap"').q.item()
    a.axhline(0, c="k", lw=0.65, ls=":")
    slope(a, u.iloc[:, [1, 0]].values, ticks, [col], "RNA change" if not i else "", qtxt(q))
a = p.panel("D", (132, 0, 51, 54), "Combined criteria", (15, 10, 4, 12))
z = s.query('scope=="Combined" and term=="Gap"')
forest(
    a, z, ["CCR6", "C1Q", "WNT2B"], [LINE[k] for k in ["T", "MonoMac", "Fibroblast"]], "Gap (log2)"
)
for i, v in enumerate(z.itertuples()):
    a.text(0.96, i - 0.29, qtxt(v.q), ha="right", transform=a.get_yaxis_transform())
a = p.panel("E", (0, 54, 46, 60), "IgG plasma cells", (13, 9, 5, 10))
d = pd.read_pickle(Q / "link.pkl")[1].query("history=='IN'")
ig = pd.read_pickle(HERE / "cells23/private/scores282122.pkl")[1]["Parent"]["IgG dominant"]
ig = np.column_stack(
    [ig.loc[d[c]].set_axis(d.donor).groupby(level=0).mean() for c in ["key", "key_end"]]
)
slope(
    a,
    ig,
    ["Pre", "Post"],
    [PURPLE],
    "Plasma cells (%)",
    qtxt(r("fractions").query("scope=='Local' and term=='IgG dominant'").q.iloc[0]),
)
a = p.panel("F", (46, 54, 77, 60), "Sources of mediator RNA", (20, 17, 4, 16))
u = r("shares").query('scope=="Local"').rename(columns={"term": "col", "group": "row"})
names = ["WNT2B", "IL6", "Other fibroblasts", "C1Q", "IL1B", "Mononuclear phagocytes"]
t = ["IL6", "CXCL1", "CCL2", "IL11", "MMP3", "CXCL8", "Pool"]
im = dots(a, u, t, names, t, ["WNT2B", "IL6 Fib.", "Other Fib.", "C1Q", "IL1B", "MNP"], 25, 52)
cb(p, im, (81, 61, 26, 2.6), 25, "Share (pp)")
a.axhline(2.5, c="white", lw=1.5)
a.axvline(5.5, c="white", lw=1.4)
a = p.panel("G", (123, 54, 60, 60), "WNT2B+ contribution", (21, 10, 5, 12))
z = r("partition").query("scope=='Local' and subtype=='WNT2B'")
forest(a, z, ["Cell mix", "Within-cell", "Total"], [TEAL, BLUE, PURPLE], "Change (CP10k)", [2])
for i, v in enumerate(z.itertuples()):
    a.text(0.98, i - 0.29, qtxt(v.q), ha="right", transform=a.get_yaxis_transform())
a = p.panel("H", (0, 114, 49, 62), "Skin response", (14, 13, 5, 9))
a.axhline(0, c="k", lw=0.7, ls=":")
m = pd.read_pickle(HERE / "core23/private/phases.pkl")
for k, col, lab in [("Residency", TEAL, "Residency"), ("T17", RED, "Type 17")]:
    ys = []
    for d0 in m.values():
        if "T17" not in d0:
            continue
        v = d0.groupby("week")[k].mean().to_numpy()
        u = v - v[0]
        ys.append(u)
        a.plot(range(3), u, c=col, lw=0.75, alpha=0.36)
    a.plot(range(3), np.mean(ys, 0), "-o", color=col, label=lab, lw=1.8)
a.legend(loc="lower left", handlelength=0.82, labelspacing=0.15)
a.set_ylim(-2.17, 0.24)
a.set_xlim(-0.19, 2.19)
a.set_ylabel("Change (SD)")
a.set_xticks(range(3), ["Pre", "Mid", "Last"])
a.text(0.5, 1.05, "q = 0.034", ha="center", transform=a.transAxes)
a = p.panel("I", (49, 114, 68, 62), "Transcriptional changes", (20, 13, 5, 10))
m = read("trials").query('arm=="Active"')
b = m.pivot(index=["study", "organ"], columns="term", values="beta").reset_index()
z = (
    read("studies", "Matrix23")
    .query("panel=='Common'")
    .pivot(index="study", columns="marker", values="beta")
)
b = b.join(z[["Matrix", "Mediators"]].rename(columns={"Mediators": "Med"}), on="study")
assert len(b) == 15 and b.Matrix.notna().all()
labs = ["Junctions", "Adhesion", "Matrix", "Med"]
names = ["Junctions", "Adhesion", "Matrix", "Mediators"]
for j, i in enumerate(labs):
    for r0, organ in enumerate(tissue[:3]):
        v = b[b.organ.eq(organ)][i].values
        a.scatter(
            v,
            np.full(len(v), j + (0.19 * (r0 - 1))),
            s=14,
            linewidth=0.3,
            edgecolor="white",
            color=cols[organ],
        )
a.axvline(0, c="black", ls=":", lw=0.7)
a.set_yticks(range(4), names)
a.set_ylim(3.47, -0.5)
a.set_xlabel("Change (SD)")
a.spines.left.set_visible(False)
a.tick_params(axis="y", length=0)
a = p.panel("J", (117, 114, 66, 62), "Junctions vs adhesion", (18, 12, 4, 12))
v = (
    read("pooled")
    .query("estimand=='Paired' and term=='Vascular vs adhesion'")
    .set_index("organ")
    .loc[tissue]
)
forest(a, v, ["Skin", "Synovium", "Gut", "All"], [cols[k] for k in tissue], "Gap (SD)", [3])
for i, k in enumerate(tissue[:3]):
    a.scatter(-0.2 + i * 0.43, 1.07, color=cols[k], s=15, transform=a.transAxes, clip_on=False)
    a.text(-0.15 + i * 0.43, 1.07, k, transform=a.transAxes, va="center")
a.text(0.97, 2.73, "q < 0.001", transform=a.get_yaxis_transform(), ha="right")
a = p.panel("K", (0, 176, 69, 67), "Surgery to month 6", (24, 15, 5, 13))
v = read("changes", "Clinical24").query("tissue=='Endoscopy vs inflamed'")
names = ["Mediators", "Myeloid stress", "Secretory", "Type 17", "Residency"]
a.axvline(0, lw=0.7, c="black", ls=":")
for j, (k, col) in enumerate([("i0", BLUE), ("Recurrence", RED)]):
    for i, pt in enumerate(v[v.condition == k].set_index("marker").loc[names].itertuples()):
        y = 4 - i + 0.16 * (1 - 2 * j)
        a.plot([pt.lo, pt.hi], [y, y], lw=1, c=col)
        a.plot(pt.beta, y, "o", ms=4, mec=col, mfc=col if pt.q < 0.05 else "white")
    a.scatter(-0.2 + j * 0.55, 1.1, c=col, s=15, transform=a.transAxes, clip_on=False)
    a.text(-0.13 + j * 0.55, 1.1, ["i0", "≥i1"][j], transform=a.transAxes, va="center")
a.set_yticks(range(4, -1, -1), names)
a.set_ylim(-0.5, 4.52)
a.set_xlabel("Change (SD)")
a.spines.left.set_visible(False)
a.tick_params(axis="y", length=0)
a = p.panel("L", (69, 176, 60, 67), "Endoscopic activity", (23, 17, 4, 12))
z = read("baseline", "Clinical24").rename(columns={"marker": "row", "endpoint": "col"})
im = dots(a, z, ["any", "moderate", "ileal"], names, ["≥i1", "≥i2", "i2b+"], names, 0.8, 0)
cb(p, im, (96, 183, 23, 2.6), 0.8, "Gap (SD)")
a = p.panel("M", (129, 176, 54, 67), "Later involvement", (13, 13, 4, 12))
for j, (e, n, k, col) in enumerate([(13, 32, "Prior", RED), (5, 79, "None", BLUE)]):
    a.bar(j, 100 * e / n, color=col, width=0.58)
    a.text(j, 100 * e / n + 2, f"{e}/{n}", ha="center")
a.set_ylabel("Active sites (%)")
a.set_xlim(-0.56, 1.56)
a.set_ylim(0, 57)
a.set_xticks([0, 1], ["Prior", "None"])
a.text(0.5, 1.025, "Adjusted q = 0.012", transform=a.transAxes, ha="center")
done(p)
