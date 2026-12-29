"""S59 comparison of activity and clinical follow-up."""

from himofig import *
from matplotlib.colors import LinearSegmentedColormap
import qa_pdf

D = HERE / "outcome23"
Q = D / "private"
O = D / "public"


def table(k):
    return pd.read_table(O / f"Outcome23_{k}.tsv")


def ci(a, t, nm, c, xb, xt, xl, hr=False):
    a.axvline(1 if hr else 0, ls=":", c="k", lw=0.65)
    if hr:
        a.set_xscale("log", base=2)
    for j, v in enumerate(t.itertuples()):
        color = c[j % len(c)]
        a.plot([v.lo, v.hi], [j, j], color=color, lw=1.2)
        a.scatter(v.hr if hr else v.beta, j, s=24, color=color, zorder=4)
        if v.q < 0.05:
            a.annotate(
                "***" if v.q < 0.001 else "**" if v.q < 0.01 else "*",
                (v.hi, j),
                xytext=(1.5, -1.6),
                textcoords="offset points",
                size=9,
                va="center",
            )
    a.set(
        yticks=range(len(t)),
        yticklabels=nm,
        ylim=(len(t) - 0.40, -0.60),
        xticks=xt,
        xticklabels=xt,
        xlim=xb,
        xlabel=xl,
    )
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


def km(a, k, c, xl, xt):
    t = pd.read_pickle(Q / f"index_{k}.pkl")
    s = 100.0
    u = [0]
    v = [s]
    for time, g in t.groupby("time"):
        s *= 1 - g.event.sum() / (t.time >= time).sum()
        u.append(time)
        v.append(s)
        if not g.event.all():
            a.plot(time, s, "|", ms=6, c="k")
    a.step(u, v, where="post", c=c, lw=1.6)
    a.set(
        xlabel=xl,
        xticks=xt,
        xlim=(-0.03 * max(xt), 1.05 * max(xt)),
        yticks=[0, 25, 50, 75, 100],
        ylim=(-4, 108),
        ylabel="Event free (%)",
    )
    a.text(
        0.97,
        0.05,
        f"{int(t.event.sum())} events in {len(t)}",
        ha="right",
        va="bottom",
        transform=a.transAxes,
    )


p = Page("S59", 203)
d = table("activity")
e = table("relapse")
f = table("flare")
co = ["GSE53306", "GSE59071", "GSE179285"]
names = ["Visits", "Groups", "Sites"]
a = p.panel("A", (0, 0, 80, 84), "Mucosal activity in UC", (27, 15, 3, 14))
a.tick_params(length=0)
a.spines[:].set_visible(False)
a.xaxis.tick_top()
ls = [
    "Myeloid stress",
    "CXCL1/8",
    "Interferon",
    "CXCL9/10",
    "REG1A/B",
    "GZMA/GNLY",
    "CD247/CD2",
    "JCHAIN/SDC1",
    "C1Q",
    "IL23R/CCL20",
    "CXCR6/ZNF683",
]


def arr(k):
    return d.pivot(index="signal", columns="series", values=k).loc[ls, co].values


cm = LinearSegmentedColormap.from_list("RNA", [BLUE, "#9FC8DF", "white", "#F9C195", RED])
im = a.imshow(arr("beta"), vmin=-2, vmax=2, aspect="auto", cmap=cm)
a.set_yticks(np.arange(len(ls)), ls)
a.set_xticks([0, 1, 2], names)
i, j = np.where(arr("q") < 0.05)
a.scatter(j, i, c="black", s=10)
bar = p.fig.colorbar(im, cax=p.sub((31, 73, 37, 2.3)), orientation="horizontal", ticks=[-2, 0, 2])
bar.ax.tick_params(length=1.7, pad=1)
a = p.panel("B", (80, 0, 103, 48), "Shared activity signals", (19, 9, 3, 13))
g = d.set_index("signal").loc[ls[:2]]
ci(
    a,
    g,
    names * 2,
    [BLUE, PURPLE, TEAL],
    (-0.05, 2.49),
    [0, 0.5, 1, 1.5, 2],
    "Activity difference (SD)",
)
a.axhline(2.5, c="black", lw=0.55)
for i, s in enumerate(ls[:2]):
    a.text(0.042, 0.975 - i * 0.51, s, va="top", ha="left", transform=a.transAxes)
a = p.panel("C", (80, 48, 103, 36), "Activity index in held-out studies", (19, 9, 3, 13))
g = d[d.signal == "Activity index"]
ci(
    a,
    g,
    names,
    [BLUE, PURPLE, TEAL],
    (-0.05, 2.49),
    [0, 0.5, 1, 1.5, 2],
    "Activity difference (SD)",
)
a = p.panel("D", (0, 84, 60, 59), "UC in remission", (14, 9, 4, 14))
km(a, "169360", BLUE, "Years", [0, 3, 6, 9, 12])
a = p.panel("E", (60, 84, 123, 59), "Relapse after a remission biopsy", (27, 8, 65, 14))
ss = ls[:6] + ls[6:8] + ls[8:] + ["Retention gap", "Activity index"]
u = e.set_index("signal").loc[ss].reset_index()
for j in [0, 1]:
    if j:
        a = p.sub((149, 92, 30, 37))
    t = u.iloc[7 * j : 7 * (j + 1)]
    ci(a, t, t.signal, [BLUE], (0.18, 6), [0.25, 1, 4], "HR per SD", True)
    if j:
        a.set_ylim(6.6, -0.6)
a = p.panel("F", (0, 143, 60, 60), "RA after withdrawal", (14, 9, 4, 14))
km(a, "122612", RED, "Days", [0, 50, 100, 150, 200])
a = p.panel("G", (60, 143, 65, 60), "Blood CD4 T cells", (27, 10, 4, 14))
t = f[f.strata == "Sequencing"]
ci(a, t, t.signal, [RED], (0.44, 3), [0.5, 1, 2], "HR per SD", True)
a = p.panel("H", (125, 143, 58, 60), "Effector genes", (21, 10, 4, 14))
t = f[f.signal == "Effector"]
ci(a, t, ["Seq.", "Extract.", "None"], [RED], (0.44, 3), [0.5, 1, 2], "HR per SD", True)
p.save()
print(qa_pdf.audit("S59", p.dir.parent)[0][:20])
