from himofig import *

read = lambda k: pd.read_table("clinical/public/" + k + ".tsv")
p = Page("Clinic", height=157)
points, pr = pd.read_pickle("clinical/points.pkl")


def marks(a, y, t, c):
    a.errorbar(t.beta, y, xerr=[[t.beta - t.lo], [t.hi - t.beta]], fmt="o", ms=4, c=c, capsize=2)
    if t.q < 0.05:
        a.text(t.hi + 0.03, y, "*", va="center", size=11)


def line(a):
    a.axvline(0, color="k", lw=0.65, ls=":")


s = read("Pathology").query('panel=="Local"')
a = p.panel("A", (0, 0, 65, 51), "Mucosal RNA and injury", (15, 9, 5, 12))
line(a)
for m, y in zip(["CD", "UC"], [1, 0]):
    for l, d, c in zip(["Serum", "Lineages"], [0.14, -0.14], [TEAL, PURPLE]):
        marks(a, y + d, s.query("disease==@m and model==@l").iloc[0], c)
a.text(0.02, 0.918, "Serum", transform=a.transAxes, bbox=dict(fc="white", ec="none", pad=0.2))
a.text(0.5, 0.918, "+ Markers", transform=a.transAxes)
for x, c in [(-0.04, TEAL), (0.442, PURPLE)]:
    a.scatter(x, 0.965, transform=a.transAxes, s=14, c=c, clip_on=False)
a.set(
    xlim=(-0.32, 0.85),
    yticks=[0, 1],
    yticklabels=["UC", "CD"],
    ylim=(-0.45, 1.86),
    xlabel="Histology slope",
    xticks=[-0.25, 0, 0.25, 0.5, 0.75],
)
for i, (dx, c) in enumerate([("CD", BLUE), ("UC", RED)]):
    a = p.panel(
        "BC"[i],
        (65 + i * 59, 0, 59, 51),
        dx + " sites (n = " + ("28" if not i else "21") + ")",
        (13, 9, 4, 12),
    )
    t = points.query("disease==@dx")
    r = read("Site_contrasts").query('panel=="Myeloid" and disease==@dx').iloc[0]
    line(a)
    a.axhline(0, color="k", lw=0.65, ls=":")
    a.scatter(t.Myeloid, t.pathology, c=c, s=13, alpha=0.8, ec="none")
    a.set(
        xlim=(-2.6, 3.3),
        ylim=(-7, 16.5),
        yticks=[-5, 0, 5, 10],
        xticks=[-2, 0, 2],
        xlabel="Δ Myeloid RNA",
        ylabel="Δ Histology",
    )
    a.text(
        0.5,
        0.98,
        f"ρ = {r.rho:.2f}   q = {r.q:.3f}",
        transform=a.transAxes,
        ha="center",
        va="top",
        bbox=dict(facecolor="white", edgecolor="none", pad=0.4),
    )
for i, dx in enumerate(["CD", "UC"]):
    a = p.panel("DE"[i], (i * 91.5, 51, 91.5, 53), dx + " histology across centers", (29, 9, 6, 12))
    line(a)
    t = read("Protein_transfer").query('disease==@dx and holdout=="Both"')
    for j, (_, r) in enumerate(t.iterrows()):
        marks(a, 3 - j, r.rename({"gain": "beta"}), [TEAL, PURPLE, BLUE, RED][j])
    a.set(
        yticks=range(4),
        yticklabels=["Two pairs", "Four | cells", "Cell markers", "Four genes"],
        ylim=(-0.45, 3.45),
        xlabel="Reduction in absolute error",
    )
    if i:
        a.set(xlim=(-0.65, 0.75), xticks=[-0.5, 0, 0.5])
    else:
        a.set(xlim=(-0.2, 0.4), xticks=[-0.2, 0, 0.2, 0.4])
for i, m in enumerate(["Early", "S100", "Tcell"]):
    a = p.panel(
        "FGH"[i],
        (61 * i, 104, 61, 53),
        ["Early response", "S100 module", "Cytotoxicity"][i],
        (12, 9, 5, 12),
    )
    line(a)
    t = read("Pairs_in_tissue").query("outcome==@m")
    for j, dx in enumerate(["CD", "UC"]):
        for k, (_, r) in enumerate(t.query("disease==@dx").iterrows()):
            marks(a, 1 - j + 0.23 - k * 0.23, r, [BLUE, RED, "k"][k])
    for x, c, label in zip([0, 0.34, 0.69], [BLUE, RED, "k"], ["9/10", "8/12", "Diff."]):
        a.scatter(x, 0.951, transform=a.transAxes, s=14, c=c, clip_on=False)
        a.text(x + 0.045, 0.951, label, transform=a.transAxes, va="center")
    a.set(
        yticks=[1, 0],
        yticklabels=["CD", "UC"],
        xlim=(-0.72, 1.50),
        ylim=(-0.48, 1.72),
        xticks=[-0.5, 0, 0.5, 1],
        xlabel="Adjusted slope",
    )
p.save()
