from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from scipy import stats
from pathlib import Path
import qa_pdf

D = Path(__file__).resolve().parent
Q = D / "private"


def tab(n):
    return pd.read_table(D / "public" / f"Transfer28_{n}.tsv")


def save(p):
    p.save()
    print(qa_pdf.audit(p.name, p.dir.parent)[0][:18])


def stem(a):
    a.spines.left.set_visible(False)
    a.tick_params(axis="y", length=0)


def key(a, lab, c, y=1.015):
    a.legend(
        [Line2D([], [], ls="", marker="o", color=col, ms=5) for col in c],
        lab,
        loc="lower center",
        bbox_to_anchor=(0.5, y),
        handletextpad=0.18,
        handlelength=0.9,
        columnspacing=0.7,
        ncol=len(c),
        borderaxespad=0,
    )


def qlab(v):
    return "q < 0.001" if v < 0.001 else "q = %.3f" % v


def caption(a, t, y=1.02):
    a.text(0.5, y, t, transform=a.transAxes, ha="center", va="bottom")


def box(a):
    for s in a.spines.values():
        s.set_visible(False)
    a.tick_params(length=0)


def forest(a, h, c, y=None, what="beta", marker="o"):
    if y is None:
        y = np.arange(len(h))
    for y0, (_, r) in zip(y, h.iterrows()):
        a.plot([r.lo, r.hi], [y0] * 2, color=c, lw=1.1)
        a.plot(
            r[what], y0, marker, mfc="white" if r.get("q", 0) >= 0.05 else c, mec=c, ms=4, mew=0.8
        )


def bar(p, x, y, w, cmap, v, lab):
    a = p.sub((x, y, w, 2.6))
    a.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmap, extent=[-v, v, 0, 1])
    box(a)
    a.set_xticks([-v, 0, v])
    a.set_yticks([])
    a.tick_params(pad=1)
    a.text(-1.27 * v, 0.55, lab, va="center", ha="right")


cm = LinearSegmentedColormap.from_list("pc", [BLUE, "#fbf9f5", RED])
EPI = LINE["Epithelial"]
MY = LINE["MonoMac"]
axis = [
    "Early stress",
    "IFN response",
    "S100 and complement",
    "Cytotoxic and CD1",
    "CA2 and PLVAP",
    "ITLN2 and PDPN",
]
short = ["Early stress", "IFN", "S100 / Comp.", "Cyt. / CD1", "CA2 / PLVAP", "ITLN2 / PDPN"]


def f86():
    p = Page("S86", 235)
    raw = pd.read_pickle(Q / "pairs.pkl")
    delta = pd.read_pickle(Q / "change.pkl")
    g = tab("genes").query("panel=='Full' and subset=='All'")
    g = g[g.study.isin(["GSE171012", "GSE304063"])]
    reflist = []
    for k, n in zip(["Shared", "Epithelial", "Myeloid"], [2, 5, 5]):
        z = set.intersection(*[set(v.split("|")) for v in g[g.role == k].genes])
        order = next(g[g.role == k].genes.str.split("|").__iter__())
        reflist += [v for v in order if v in z][:n]
    print(reflist)
    for j, (code, org) in enumerate([("171012", "Skin"), ("304063", "Synovium")]):
        b, t, _ = raw[code, org]
        v = delta[code, org, "All", "Full"].sort_values("Shared")
        a = p.panel("AB"[j], (j * 91.5, 0, 91.5, 66), org + "   GSE" + code, (21, 10, 4, 10))
        z = ((t - b) / b.std(ddof=0)).loc[v.index, reflist].T
        a.pcolormesh(np.arange(13) - 0.5, np.arange(13) - 0.5, z, cmap=cm, vmin=-3, vmax=3)
        a.invert_yaxis()
        a.set_yticks(np.arange(len(z)), z.index)
        a.set_xticks([])
        box(a)
        for u in (1.5, 6.5):
            a.axhline(u, color="white", lw=1.5)
        a.set_xlabel("Patients ordered by S100A8/A9 change")
        if j:
            bar(p, 158, 1, 20, cm, 3, "Δz")
        for h, k in enumerate(["Epithelial", "Myeloid"]):
            i = j * 2 + h
            a = p.panel(
                "CDEF"[i],
                (i * 45.75, 66, 45.75, 57),
                ["Skin, stress", "Skin, myeloid", "Joint, stress", "Joint, myeloid"][i],
                (11, 14, 3, 12),
            )
            c = [EPI, MY][h]
            x, y = v.Shared.rank(), v[k].rank()
            a.scatter(x, y, color=c, s=20, ec="white", lw=0.4, zorder=2)
            a.plot([1, 12], np.polyval(np.polyfit(x, y, 1), [1, 12]), lw=0.9, c=c)
            a.set(
                xlim=(0, 13),
                ylim=(0, 13),
                xticks=[1, 6, 12],
                yticks=[1, 6, 12],
                xlabel="S100A8/A9 rank",
                ylabel="Program rank",
            )
            pv = stats.spearmanr(x, y).pvalue
            caption(a, f"ρ = {x.corr(y):.2f}, " + ("P < 0.001" if pv < 0.001 else f"P = {pv:.3f}"))
    a = p.panel("G", (0, 123, 87, 112), "S100A8/A9 during treatment", (31, 16, 5, 13))
    v = (
        tab("coupling")
        .query("subset=='All' and panel=='Full'")
        .sort_values("tissue", kind="stable")
    )
    a.axvline(0, ls=":", c="k", lw=0.7)
    for i, r in enumerate(v.itertuples()):
        a.plot([r.rho_epi, r.rho_mye], [i] * 2, c="k", lw=0.65, zorder=1)
        a.scatter([r.rho_epi, r.rho_mye], [i, i], s=20, c=[EPI, MY], zorder=2, ec="white", lw=0.5)
        a.scatter(-1.2, i, c=PURPLE if r.tissue == "Skin" else TEAL, s=19, marker="s")
    stem(a)
    a.set(
        xlim=(-1.31, 1.08),
        xticks=[-1, -0.5, 0, 0.5, 1],
        yticks=range(len(v)),
        yticklabels=[f"{s.study[3:]} ({s.people})" for s in v.itertuples()],
        xlabel="Spearman ρ",
        ylim=(9.6, -0.7),
    )
    key(a, ["Stress", "Myeloid"], [EPI, MY])
    a.axhline(7.5, color="k", lw=0.65)
    a = p.panel("H", (87, 123, 96, 56), "Additional treatment studies", (13, 16, 4, 12))
    for j, (tag, c) in enumerate([("Skin", PURPLE), ("Synovium", TEAL)]):
        u = v[v.tissue == tag].difference
        a.scatter(j + np.linspace(-0.16, 0.16, len(u)), u, color=c, s=18, ec="white", lw=0.35)
        a.plot(j + np.array([-0.22, 0.22]), [u.mean()] * 2, color="k")
        a.text(
            j,
            1.05,
            qlab(tab("sign").set_index("tissue").loc[tag, "q"]),
            ha="center",
            transform=a.get_xaxis_transform(),
        )
    a.axhline(0, c="k", ls=":", lw=0.65)
    a.set(
        xlim=(-0.55, 1.55),
        xticks=[0, 1],
        xticklabels=["Skin (8)", "Synovium (2)"],
        ylabel="Difference in ρ",
        ylim=(-1.35, 1.35),
        yticks=[-1, 0, 1],
    )
    a = p.panel("I", (87, 179, 96, 56), "Skin versus synovium", (27, 11, 22, 13))
    hh = tab("RNA").query("panel=='Full' and subset=='All'").rename(columns={"q_boot": "q"})
    forest(a, hh, BLUE, what="difference")
    for j, r in enumerate(hh.itertuples()):
        a.text(1.04, j, qlab(r.q), va="center", transform=a.get_yaxis_transform())
    stem(a)
    a.set(
        yticks=[0, 1],
        yticklabels=hh.drug,
        ylim=(1.6, -0.6),
        xlabel="Difference in coupling",
        xlim=(-0.35, 3.3),
        xticks=[0, 1, 2, 3],
    )
    a.axvline(0, c="k", ls=":", lw=0.65)
    save(p)


if __name__ == "__main__":
    f86()
