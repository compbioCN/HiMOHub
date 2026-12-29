from himofig import *
import qa_pdf
from matplotlib.patches import Patch

D = Path(__file__).resolve().parent
x = pd.read_pickle(D / "local.pkl")
m = pd.read_table(D / "public/paired.tsv").query("population=='MonoMac'")
s = pd.read_table(D / "public/source.tsv")
fig = Page("S39", 226)


def stars(q):
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


for j, pr in enumerate(["GSE194078", "GSE133028", "GSE138266"]):
    g = x[x.project == pr]
    u = m[m.project == pr].set_index("feature")
    b = g[g.site == "Blood"].sort_values("pair")
    l = g[g.site == "CSF"].sort_values("pair")
    blood = "PB" if j == 1 else "PBMC"
    a = fig.panel("ABC"[j], (j * 61, 0, 61, 51), pr + f" (n = {len(b)})", (13, 8, 3, 11))
    for i in range(len(b)):
        a.plot(
            [b.S100.iloc[i], l.S100.iloc[i]],
            [b.C1Q.iloc[i], l.C1Q.iloc[i]],
            color="#AFBAC9",
            lw=0.65,
            zorder=1,
        )
    for v, c, name in [(b, BLUE, blood), (l, RED, "CSF")]:
        a.scatter(v.S100, v.C1Q, s=19, c=c, lw=0.35, edgecolors="white", zorder=2, label=name)
    a.legend(loc="upper right", handlelength=1)
    a.set(
        xlim=(-0.12, 3.8),
        xticks=[0, 1, 2, 3],
        ylim=(-0.11, 2.22),
        yticks=[0, 0.5, 1, 1.5, 2],
        xlabel="S100 score" + stars(u.loc["S100", "q"]),
        ylabel="C1Q score" + stars(u.loc["C1Q", "q"]),
    )
    a = fig.panel(
        "DEF"[j],
        (j * 61, 51, 61, 48),
        ["Demyelinating disease", "Multiple sclerosis", "Multiple sclerosis"][j],
        (13, 8, 2, 10),
    )
    for w, gene in enumerate(["FOLR2", "Lipid"]):
        ix = 2.6 * w
        for v, h in zip(b[gene], l[gene]):
            a.plot([ix, ix + 1], [v, h], color="#9DAAB9", lw=0.75, zorder=1)
        for s1, v, c in [(ix, b, BLUE), (ix + 1, l, RED)]:
            a.scatter([s1] * len(b), v[gene], s=14, ec="white", lw=0.35, c=c, zorder=2)
        a.text(
            ix + 0.5,
            1.04,
            ("Lipid" if w else "FOLR2") + stars(u.loc[gene, "q"]),
            ha="center",
            va="bottom",
        )
    a.set(
        xlim=(-0.65, 4.25),
        xticks=[0, 1, 2.6, 3.6],
        xticklabels=[blood, "CSF"] * 2,
        ylim=(-0.055, 1.2),
        yticks=[0, 0.5, 1],
        ylabel="Mean expression",
    )
    a = fig.panel("GHI"[j], (j * 61, 99, 61, 79), pr, (18, 8, 2, 11))
    genes = [
        "C1QA",
        "C1QB",
        "C1QC",
        "APOE",
        "APOC1",
        "TREM2",
        "GPNMB",
        "FOLR2",
        "LYVE1",
        "MRC1",
        "CD163",
        "S100A8",
        "S100A9",
        "S100A12",
        "VCAN",
        "FCN1",
    ]
    a.axvline(0, lw=0.7, c="black")
    for k, r in enumerate(u.loc[genes].itertuples()):
        c = RED if r.delta > 0 else BLUE
        a.barh(k, r.delta, height=0.59, color=c)
        a.plot([r.lo, r.hi], [k, k], lw=0.68, c="black")
        a.text(
            (r.hi + 0.16 if r.delta > 0 else r.lo - 0.16),
            k + 0.2,
            stars(r.q),
            ha="left" if r.delta > 0 else "right",
            va="center",
        )
    a.set(
        xlim=(-5.9, 3.1),
        xticks=[-4, -2, 0, 2],
        ylim=(15.6, -0.6),
        yticks=range(len(genes)),
        yticklabels=genes,
        xlabel="CSF minus " + blood,
    )
    a.tick_params(axis="y", length=0, pad=3)
    a.spines["left"].set_visible(False)
    a = fig.panel("JKL"[j], (j * 61, 178, 61, 48), "CSF transcript sources", (15, 14, 4, 10))
    z = (
        s[(s.project == pr) & (s.site == "CSF")]
        .pivot(index="panel", columns="lineage", values="share")
        .loc[["C1Q", "Lipid", "S100", "Effector"]]
    )
    base = 0
    cols = [LINE["MonoMac"], LINE["T"], PAL[2]]
    for c, values in zip(cols, [z.MonoMac, z["T"], 1 - z.MonoMac - z["T"]]):
        a.barh(np.arange(len(z)), values * 100, left=base, color=c, height=0.72)
        base += values * 100
    a.legend(
        [Patch(color=c, lw=0) for c in cols],
        ["Mo/Mφ", "T", "Other"],
        ncol=3,
        bbox_to_anchor=(1.05, 1),
        loc="lower right",
        columnspacing=0.6,
        handlelength=1,
        borderpad=0.1,
    )
    a.set(
        xlim=(0, 100),
        xticks=[0, 50, 100],
        ylim=(len(z) - 0.5, -0.5),
        yticks=range(len(z)),
        yticklabels=z.index,
        xlabel="Normalized RNA (%)",
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
fig.rects = dict(sorted(fig.rects.items()))
fig.titles = dict(sorted(fig.titles.items()))
fig.save()
issues, docs, images = qa_pdf.audit("S39", fig.dir.parent)
qa_pdf.table(D / "qa.tsv", ["doc", "level", "check", "details"], issues)
qa_pdf.table(
    D / "fonts.tsv",
    ["doc", "characters", "fonts", "min_size", "max_size", "images", "min_dpi", "margin_pt"],
    docs,
)
print(issues[:40])
