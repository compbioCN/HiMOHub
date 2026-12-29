from himofig import *


def read(n, f="regulation"):
    return pd.read_table(f + "/public/" + n + ".tsv")


p = Page("Risk", height=122)
r = read("Risk_replication")
k = read("Matched_risk_genes")
e = read("external", "external").query("primary==True and study=='Pooled' and site=='Ileum'")
d = read("specificity", "external").query("site=='Ileum' and test=='Other cells only'")
h = read("Other_lineages")
col = {"KSR1": BLUE, "JAK2": RED}


def zero(a):
    a.axvline(0, c="k", ls=":", lw=0.7, zorder=-3)


def bar(a, i, t, c, star=True):
    a.errorbar(
        t.beta, i, xerr=[[t.beta - t.lo], [t.hi - t.beta]], color=c, capsize=2, ms=4, fmt="o"
    )
    if star and t.q < 0.05:
        a.text(t.hi + 0.04, i, "*", va="center", size=11)


a = p.panel("A", (0, 0, 58, 61), "Ileal inflammation", (14, 9, 4, 12))
zero(a)
a.axhline(0, c="k", ls=":", lw=0.7, zorder=-3)
a.scatter(r.beta_A, r.beta_B, s=13, c=TEAL, alpha=0.7, lw=0)
for _, t in r.query("joint_q<0.05").iterrows():
    a.scatter(t.beta_A, t.beta_B, s=22, c=col[t.gene], edgecolors="k", lw=0.4)
    a.annotate(
        t.gene,
        (t.beta_A, t.beta_B),
        xytext=(-5, 0),
        textcoords="offset points",
        ha="right",
        va="center",
    )
a.set(
    xlim=(-0.87, 0.92),
    ylim=(-0.83, 1.25),
    xticks=[-0.5, 0, 0.5],
    yticks=[-0.5, 0, 0.5, 1],
    xlabel="Slope in release A",
    ylabel="Slope in B",
)
a = p.panel("B", (58, 0, 70, 61), "Ileum minus blood", (27, 9, 4, 12))
zero(a)
s = k.query('series=="Gap" and q<0.05').sort_values("beta")
for i, (_, t) in enumerate(s.iterrows()):
    bar(a, i, t, BLUE if t.beta > 0 else RED, False)
a.set(
    yticks=range(len(s)),
    yticklabels=[
        v.gene + "  " + ("M" if v.lineage == "MonoMac" else v.lineage) for _, v in s.iterrows()
    ],
    ylim=(-0.5, 5.5),
    xticks=[-1, 0, 1],
    xlim=(-1.6, 1.55),
    xlabel="RNA difference slope",
)
a = p.panel("C", (128, 0, 55, 61), "Myeloid KSR1", (15, 9, 4, 12))
zero(a)
for i, (_, t) in enumerate(k.query("gene=='KSR1'").iterrows()):
    bar(a, 2 - i, t, [BLUE, TEAL, PURPLE][i])
a.text(
    0.5,
    0.98,
    "n = 64 pairs",
    ha="center",
    va="top",
    transform=a.transAxes,
    bbox=dict(fc="white", ec="none", pad=0.3),
)
a.set(
    yticks=[2, 1, 0],
    yticklabels=["Ileum", "Blood", "Gap"],
    ylim=(-0.55, 2.86),
    xlim=(-0.98, 1.64),
    xticks=[-0.5, 0, 0.5, 1],
    xlabel="Adjusted slope",
)
for i, g in enumerate(["KSR1", "JAK2"]):
    a = p.panel(
        "DE"[i], (i * 62, 61, 62, 61), ["Myeloid KSR1", "Epithelial JAK2"][i], (19, 10, 4, 12)
    )
    zero(a)
    for j, u in enumerate([r, h]):
        v = u[u.gene == g].iloc[0]
        for m, k0 in enumerate("AB"):
            row = pd.Series({key: v[key + "_" + k0] for key in ["lo", "hi", "beta", "q"]})
            bar(a, 2 - m + 0.15 - 0.3 * j, row, [BLUE, RED][j], False)
    for j, u in enumerate([e, d]):
        t = u[u.gene == g].iloc[0]
        bar(a, 0.15 - 0.3 * j, t, [BLUE, RED][j])
    a.set(
        yticks=[2, 1, 0],
        yticklabels=["A", "B", "External"],
        ylim=(-0.48, 2.85),
        xlim=(-0.35, 1.65),
        xticks=[0, 0.5, 1, 1.5],
        xlabel="Ileal RNA slope",
    )
    for j, (col1, txt) in enumerate(zip([BLUE, RED], ["All", "Other"])):
        a.scatter([0.05 + 0.43 * j], [0.933], transform=a.transAxes, c=col1, s=15)
        a.text(
            0.11 + 0.43 * j,
            0.933,
            txt,
            va="center",
            transform=a.transAxes,
            bbox=dict(fc="white", ec="none", pad=0.3),
        )
a = p.panel("F", (124, 61, 59, 61), "CD histology", (16, 10, 4, 12))
zero(a)
t = read("Clinical_risk_genes").query("disease=='CD' and outcome=='Pathology'")
for i, g in enumerate(["KSR1", "JAK2"]):
    for j, (_, row) in enumerate(t[t.gene == g].iterrows()):
        bar(a, 1 - i + 0.13 - 0.26 * j, row, [TEAL, PURPLE][j])
a.text(
    0.5,
    0.98,
    "n = 118",
    ha="center",
    va="top",
    transform=a.transAxes,
    bbox=dict(fc="white", ec="none", pad=0.3),
)
a.set(
    yticks=[1, 0],
    yticklabels=["KSR1", "JAK2"],
    ylim=(-0.48, 1.68),
    xticks=[-0.25, 0, 0.25, 0.5, 0.75],
    xlim=(-0.34, 0.86),
    xlabel="Histology slope",
)
p.save()
