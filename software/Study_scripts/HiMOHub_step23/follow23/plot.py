from himofig import *
import qa_pdf
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

P = HERE / "follow23/public"


def rd(k):
    return pd.read_table(P / f"Follow23_{k}.tsv")


p = Page("S57", 243)
std = [100833, 112366, 139179]
c = rd("counts").query("history=='Any'")
f = rd("effects")
for j, (s, title) in enumerate(
    zip(std, ["Week 6 to week 22", "Induction to maintenance", "Week 26 to week 52"])
):
    a = p.panel("ABC"[j], (j * 61, 0, 61, 46), title, (14 if j == 0 else 10, 9, 5, 9))
    h = c.query("study==@s").set_index("index_status").loc[["Quiet", "Active"]]
    a.bar([0, 1], h.site_rate * 100, width=0.64, color=[TEAL, RED])
    a.set(
        xlim=(-0.58, 1.58),
        ylim=(0, 105),
        xticks=[0, 1],
        xticklabels=["Quiet", "Active"],
        yticks=[0, 25, 50, 75, 100],
    )
    if j == 0:
        a.set_ylabel("Later activity (%)")
    for i, r in enumerate(h.itertuples()):
        a.text(
            i,
            r.site_rate * 100 + 2,
            str(r.later_events) + "/" + str(r.sites),
            va="bottom",
            ha="center",
        )
cm = LinearSegmentedColormap.from_list("signed", [BLUE, "#a9d6e8", "white", "#f7c18a", RED])
terms = [
    "IgG",
    "IgA",
    "C1Q",
    "Residency",
    "T17",
    "Fibroblast inflammation",
    "Myeloid inflammation",
    "Epithelial injury",
    "CXCL",
    "IFN",
    "IgG vs IgA",
    "C1Q vs MNP",
    "Residency vs T17",
    "Inflammatory vs stromal",
]
labs = [
    "IGHG1",
    "IGHA1",
    "C1Q",
    "Residency",
    "T17",
    "Six genes",
    "Myeloid",
    "Injury",
    "CXCL9/10",
    "IFN",
    "IgG – IgA",
    "C1Q – MNP",
    "Resid. – T17",
    "Six – stroma",
]
for j, s in enumerate(std):
    a = p.panel("DEF"[j], (j * 61, 46, 61, 81), "GSE" + str(s), (23, 14, 4, 12))
    z = f[f.study == s]
    tests = ["Concurrent", "Future", "Quiet"][: 2 if j == 2 else 3]

    def arr(k):
        return z.pivot(index="marker", columns="test", values=k).loc[terms, tests].to_numpy()

    im = a.imshow(arr("beta"), cmap=cm, vmin=-28, vmax=28, aspect="auto")
    a.set_xticks(range(len(tests)), ["Now", "Later", "Quiet"][: len(tests)])
    a.xaxis.tick_top()
    a.set_yticks(range(len(terms)), labs)
    a.tick_params(length=0, pad=1.8)
    a.spines[:].set_visible(False)
    a.axhline(9.5, c="k", lw=0.5)
    y, x = np.where(arr("q") < 0.05)
    a.scatter(x, y, s=10, c="k")
    cb = p.fig.colorbar(
        im, orientation="horizontal", ticks=[-28, 0, 28], cax=p.sub((61 * j + 24, 117, 31, 2))
    )
    cb.ax.tick_params(length=1.5, pad=0.7)
    p.fig.text((61 * j + 19) / p.w, 1 - 118 / p.h, "pp", ha="right", va="center")


def forest(a, v, lab, color, xlab):
    a.axvline(0, ls=":", lw=0.7, c="k")
    for i, r in enumerate(v.itertuples()):
        a.plot([r.lo, r.hi], [i, i], lw=1.2, c=color)
        a.scatter(r.beta, i, fc=color if r.q < 0.05 else "white", s=18, ec=color, zorder=3)
        if r.q < 0.05:
            a.annotate(
                "***" if r.q < 0.001 else "**" if r.q < 0.01 else "*",
                (r.hi, i),
                xytext=(1, -1.4),
                textcoords="offset points",
                va="center",
            )
    a.set(yticks=range(len(v)), yticklabels=lab, ylim=(len(v) - 0.5, -0.5), xlabel=xlab)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.xaxis.set_major_locator(MaxNLocator(3))


b = rd("blood")
for j, e in enumerate(["Tissue", "Blood", "Tissue minus blood"]):
    a = p.panel("GHI"[j], (j * 61, 127, 61, 55), e, (19, 8, 4, 12))
    v = b[b.effect == e].set_index("marker").loc[[terms[k] for k in [0, 2, 3, 5, 6, 7, 8]]]
    forest(
        a,
        v,
        [labs[k] for k in [0, 2, 3, 5, 6, 7, 8]],
        [TEAL, BLUE, PURPLE][j],
        "Later activity (pp)",
    )
    a.set_xlim(-25, 42)
    a.set_xticks([-20, 0, 20, 40])
a = p.panel("J", (0, 182, 61, 61), "RNA source", (14, 13, 4, 12))
h = (
    rd("attribution")
    .query("history=='All pairs' and visit=='Post'")
    .pivot(index="marker", columns="cell_type", values="mean")
)
keys = ["MMP3", "CXCL1", "CCL2", "IL11", "IL6", "CXCL8", "Six"]
xx = np.arange(len(keys))
y = np.zeros(len(keys))
for col, co in zip(["Fibroblast", "MonoMac", "Other"], [TEAL, PURPLE, GOLD]):
    x = h.loc[keys, col].to_numpy() if col != "Other" else 100 - y
    a.barh(
        xx,
        x,
        left=y,
        height=0.78,
        color=co,
        label={"Fibroblast": "Fib.", "MonoMac": "M/M", "Other": "Other"}[col],
    )
    y += x
a.set(
    yticks=xx,
    yticklabels=keys,
    xticks=[0, 50, 100],
    xlim=(0, 100),
    ylim=(6.6, -0.6),
    xlabel="RNA share (%)",
)
a.tick_params(axis="y", length=0)
a.legend(
    loc="lower center",
    bbox_to_anchor=(0.39, 0.98),
    ncol=3,
    columnspacing=0.45,
    handlelength=0.8,
    handletextpad=0.3,
    borderpad=0,
)
v = rd("switch").query('reference=="II"')
for j, key in enumerate(["Fibroblast", "MonoMac"]):
    a = p.panel(
        "KL"[j],
        (61 + j * 61, 182, 61, 61),
        ["Fibroblast share", "Myeloid share"][j],
        (14, 10, 5, 12),
    )
    h = v[v.cell_type == key].set_index("marker").loc[keys]
    forest(a, h, keys, [TEAL, PURPLE][j], "Change gap (pp)")
    a.set_xlim(min(h.lo.min() - 2, -18), max(h.hi.max() + 13, 19))
p.save()
print(qa_pdf.audit("S57", p.dir.parent)[0][:12])
