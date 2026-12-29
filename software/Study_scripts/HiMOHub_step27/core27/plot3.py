from himofig import *
from focus import tab, sub, member, cases, P
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
import qa_pdf

p = Page("F3", 244)
EPI = LINE["Epithelial"]
MY = LINE["MonoMac"]
pop = {"Skin": PURPLE, "Gut": RED, "Joint": TEAL, "Lung": BLUE, "Gingiva": GOLD, "Nose": PAL[8]}


def save(p):
    p.save()
    flags, *_ = qa_pdf.audit(p.name, p.dir.parent)
    print(flags[:16])


def top(a, labels, cols, yy=1.01):
    a.legend(
        [Line2D([], [], marker="o", ls="", ms=5, c=c) for c in cols],
        labels,
        loc="lower center",
        bbox_to_anchor=(0.5, yy),
        ncol=len(cols),
        handletextpad=0.14,
        handlelength=0.85,
        columnspacing=0.55,
        borderaxespad=0,
    )


def axis(a):
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


def qlab(v):
    return "q < 0.001" if v < 0.001 else "q = %.3f" % v


def note(a, label):
    a.text(0.5, 1.03, label, transform=a.transAxes, ha="center", va="bottom")


def scatter(ax, cols, ds):
    x, y = ds.iloc[:, 0], ds.iloc[:, 1]
    ax.scatter(x, y, s=16, c=cols, lw=0.25, ec="white")
    ax.set_xlabel("S100A8/A9 change")
    ax.set_ylabel("Program change")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    note(ax, "n = %d, ρ = %.2f" % (len(x), x.corr(y, method="spearman")))


def dumb(a, seq, x, y, r, n1, n2, c0, c1):
    for i, v in enumerate(r.itertuples()):
        v1, v2 = getattr(v, x), getattr(v, y)
        a.plot([v1, v2], [i, i], color="#92A4B5", lw=1.1, zorder=0)
        for val, c in [(v1, c0), (v2, c1)]:
            a.plot(val, i, "o", color=c, ms=4.5)
    a.set_yticks(range(len(seq)), seq)
    a.set_ylim(len(seq) - 0.45, -0.58)
    axis(a)
    top(a, [n1, n2], [c0, c1], 1)


def build():
    a = p.panel("A", (0, 0, 69, 60), "Program sources", (14, 10, 5, 13))
    a.set(
        xlim=(-0.04, 1.04),
        ylim=(-0.04, 1.04),
        xticks=[0, 0.5, 1],
        yticks=[0, 0.5, 1],
        xlabel="Gut epithelial weight",
        ylabel="Skin epithelial weight",
    )
    a.plot([0, 1], [0, 1], ls="--", lw=0.7, color="k")
    for r in sub.itertuples():
        c = RED if r.q < 0.05 and r.beta > 0 else BLUE if r.q < 0.05 else "#97B0B9"
        a.scatter(r.mean1, r.mean2, s=23, lw=0.35, ec="white", color=c)
    for g, lab, x, y in [
        ("Epithelial stress", "Stress", 0.13, 0.96),
        ("VEGFA / AREG", "VEGFA", 0.86, 0.11),
        ("S100 response", "S100", 0.39, 0.07),
    ]:
        t = sub[sub.program == g].iloc[0]
        a.annotate(
            lab,
            (t.mean1, t.mean2),
            xytext=(x, y),
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="-", color="black", lw=0.7),
        )
    pools = pd.read_pickle(P / "pools.pkl")
    w = pools["Held out", "Equal", "Epithelial vs MonoMac"]
    for j, k in enumerate(["Epithelial stress", "S100 response"]):
        a = p.panel("BC"[j], (69 + 57 * j, 0, 57, 60), k, (13, 15, 3, 13))
        for i, t in enumerate(["Gut", "Skin"]):
            r = w.loc[t, k].dropna()
            a.scatter(
                i + np.random.default_rng(i).uniform(-0.21, 0.21, len(r)),
                r,
                s=17,
                lw=0.3,
                ec="white",
                color=pop[t],
            )
            a.plot([i - 0.29, i + 0.29], [r.mean()] * 2, lw=1.6, c="k")
        a.set(
            xlim=(-0.55, 1.55),
            ylim=(-0.04, 1.04),
            yticks=[0, 0.5, 1],
            xticks=[0, 1],
            xticklabels=[f"{t} ({w.loc[t, k].count()})" for t in ["Gut", "Skin"]],
            ylabel="Epithelial weight",
        )
        note(a, qlab(sub[sub.program == k].q.iat[0]))
    a = p.panel("D", (0, 60, 69, 66), "Individual transcripts", (19, 16, 6, 13))
    seq = ["CHI3L1", "S100A8", "S100A9", "S100A12", "KRT6A", "PI3", "IL1B", "CHIT1"]
    s = member.set_index("signal").loc[seq]
    dumb(a, seq, "mean1", "mean2", s, "Gut", "Skin", RED, PURPLE)
    a.scatter([1.09] * sum(s.q < 0.05), np.where(s.q < 0.05)[0], marker="*", color="k", s=17)
    a.set(xticks=[0, 0.5, 1], xlim=(-0.04, 1.16), xlabel="Epithelial weight")
    for i, k in enumerate(["Epithelial stress reduced", "S100 response reduced"]):
        lab = ["Stress", "S100"][i]
        a = p.panel("EF"[i], (69 + 57 * i, 60, 57, 66), lab + " without A8/A9", (13, 15, 3, 13))
        w2 = tab("weights").query('model=="Study"')
        for j, t in enumerate(["Gut", "Skin"]):
            r = w2.loc[w2.organ.eq(t), k].dropna()
            a.scatter(
                j + np.random.default_rng(j).uniform(-0.21, 0.21, len(r)),
                r,
                s=17,
                lw=0.3,
                ec="white",
                color=pop[t],
            )
            a.plot([j - 0.29, j + 0.29], [r.mean()] * 2, lw=1.6, c="k")
        a.set(
            xlim=(-0.55, 1.55),
            ylim=(-0.04, 1.04),
            yticks=[0, 0.5, 1],
            xticks=[0, 1],
            xticklabels=[f"{t} ({w2.loc[w2.organ.eq(t), k].count()})" for t in ["Gut", "Skin"]],
            ylabel="Epithelial weight",
        )
        note(a, qlab(member[member.signal == k].q.iat[0]))
    a = p.panel("G", (0, 126, 74, 118), "S100A8/A9 during treatment", (21, 17, 6, 15))
    z = tab("bulk").query('time=="Change" and arm=="Active"').copy()
    z = z.sort_values(
        by="tissue", key=lambda x: x.map({"Skin": 0, "Gut": 1, "Joint": 2}), kind="stable"
    )
    dumb(a, [s[3:] for s in z.study], "epithelial", "myeloid", z, "Stress", "Myeloid", PURPLE, TEAL)
    for tick, k in zip(a.get_yticklabels(), z.tissue):
        tick.set_color("black")
    for i, t in enumerate(z.tissue):
        a.plot(-0.60, i, "s", ms=5, color=pop[t], clip_on=False)
    for y in [6.5, 9.5]:
        a.axhline(y, c="#B4C5CD", lw=0.7)
    a.set(xlim=(-0.68, 1.08), xticks=[-0.5, 0, 0.5, 1], xlabel="Spearman ρ")
    a.axvline(0, ls=":", c="black", lw=0.6)
    records = pd.read_pickle(P / "bulk.pkl")
    for j, (id, g, t) in enumerate(
        [("117239", "Epithelial", "Skin stress"), ("45867", "Myeloid", "Synovial myeloid")]
    ):
        a = p.panel("HI"[j], (74 + 54.5 * j, 126, 54.5, 56), t, (14, 15, 4, 13))
        scatter(a, [PURPLE, TEAL][j], records[id, "Active", "Change"][["Shared", g]])
    a = p.panel("J", (74, 182, 58, 62), "Program preference", (18, 15, 5, 14))
    r = (
        tab("bulk_effects")
        .query('time=="Change"')
        .set_index("tissue")
        .loc[["Skin", "Gut", "Joint"]]
    )
    a.axvline(0, c="k", lw=0.65, ls=":")
    for i, (s, t) in enumerate(r.iterrows()):
        a.plot([t.lo, t.hi], [i] * 2, color=pop[s], lw=1.4)
        a.plot(t.beta, i, "o", mfc=pop[s] if t.q < 0.05 else "white", mec=pop[s], ms=5)
    a.set(
        yticks=range(3),
        yticklabels=["Skin", "Gut", "Joint"],
        ylim=(2.5, -0.5),
        xlim=(-1.05, 1.05),
        xticks=[-1, 0, 1],
        xlabel="Difference in ρ",
    )
    axis(a)
    note(a, "Skin vs joint, q = 0.006")
    a.text(0.5, 1.19, "", transform=a.transAxes)
    a = p.panel("K", (132, 182, 51, 62), "Matched genes", (10, 15, 4, 14))
    q = tab("fixed").query('analysis=="Common"')
    for i, t in enumerate(["Skin", "Gut", "Joint"]):
        u = q[q.organ == t].difference
        a.scatter(i + np.linspace(-0.15, 0.15, len(u)), u, c=pop[t], s=16)
        a.plot([i - 0.29, i + 0.29], [u.mean()] * 2, color="k", lw=1.3)
    a.axhline(0, color="k", ls=":", lw=0.6)
    a.set(
        xticks=[0, 1, 2],
        xticklabels=["Skin", "Gut", "Joint"],
        yticks=[-1, 0, 1],
        ylim=(-1.05, 1.05),
        xlim=(-0.5, 2.5),
    )
    note(a, "Skin vs joint, q = 0.010")
    p.save()
    print(qa_pdf.audit("F3", p.dir.parent)[0][:10])


if __name__ == "__main__":
    build()
