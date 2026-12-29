from himofig import *
import qa_pdf
from scipy import stats as st
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import LinearSegmentedColormap

D = Path("regions")
O = D / "public"
C = D / "private"


def read(k):
    return pd.read_table(O / (k + ".tsv"))


d = read("Regional_coupling").query('level=="Regional"')
u = read("Regional_adjusted").query('adjust=="Markers"')
labels = u.cohort.tolist()
counts = u.n.tolist()
colors = [PURPLE, RED, RED, GOLD, GOLD, BLUE, BLUE, TEAL, "#377b6c", "#377b6c"]
p = Page("S42", 244)


def styling(a, xlabel, lower=-0.53):
    a.set(ylim=(9.5, -0.5), xlim=(lower, 1.16), yticks=range(10), xlabel=xlabel)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.axvline(0, lw=0.65, ls="--", color="#7393ab")
    for j in [0, 2, 4, 6, 7]:
        a.axhline(j + 0.5, lw=0.4, color="#bfd2da")
    a.set_xticks([-0.5, 0, 0.5, 1] if lower < -0.5 else [0, 0.5, 1])
    a.set_xticklabels(["−.5", "0", ".5", "1"] if lower < -0.5 else ["0", "0.5", "1"])


def forest(a, j, r, c, v=None):
    est = r.r if v is None else v
    a.plot([r.lo, r.hi], [j, j], lw=1.3, c=c, solid_capstyle="round")
    a.scatter(est, j, c=c, s=22, edgecolor="white", linewidth=0.38, zorder=5)
    if r.q < 0.05:
        a.text(r.hi + 0.048, j + 0.12, "*", va="center", ha="center", weight="bold")


a = p.panel("A", (0, 0, 61, 75), "Regional intensity", (21, 9, 3, 12))
styling(a, "Correlation", -0.17)
a.set_yticklabels([l + "   " + str(n) for l, n in zip(labels, counts)])
for j, r in enumerate(d.query('program=="Effector"').itertuples()):
    forest(a, j, r, colors[j])
a = p.panel("B", (61, 0, 56, 75), "Program balance", (15, 9, 3, 12))
styling(a, "Partial correlation")
a.set_yticklabels(labels)
for j, r in enumerate(u.itertuples()):
    forest(a, j, r, colors[j])
a = p.panel("C", (117, 0, 66, 75), "Marker associations", (15, 9, 11, 12))
mat = (
    d.query('marker=="Local" and program!="Effector"')
    .pivot(index="cohort", columns="program", values="r")
    .loc[labels, ["S100", "Early", "Tcell"]]
)
pc = (
    d.query('marker=="Local" and program!="Effector"')
    .pivot(index="cohort", columns="program", values="q")
    .loc[labels, mat.columns]
)
im = a.imshow(
    mat,
    vmin=0,
    vmax=1,
    cmap=LinearSegmentedColormap.from_list("m", ["#fff8ef", "#f7c373", "#e05f48"]),
    aspect="auto",
)
a.set(yticks=range(10), yticklabels=labels, xticks=range(3), xticklabels=["S100", "Early", "Cyt."])
a.tick_params(length=0)
for s in a.spines.values():
    s.set_visible(False)
for j in range(10):
    for i in range(3):
        a.text(
            i,
            j,
            format(mat.iloc[j, i], ".2f").lstrip("0") + ("*" if pc.iloc[j, i] < 0.05 else ""),
            ha="center",
            va="center",
        )
    a.axhline(j + 0.5, c="white", lw=0.9)
for i in [0.5, 1.5]:
    a.axvline(i, c="white", lw=0.9)
bar = p.fig.colorbar(im, cax=p.sub((174, 23, 2.4, 26)), ticks=[0, 0.5, 1])
bar.ax.set_yticklabels(["0", ".5", "1"])
bar.outline.set_visible(False)
bar.ax.set_title("r", weight="normal")
a.set_xlabel("Program RNA")
points = pd.read_pickle(C / "partial.pkl")


def prob(t):
    return "q < 0.001" if t < 0.001 else f"q = {t:.3f}"


for i, (l, title) in enumerate(
    zip(
        ["Gut", "AD 2", "Airway", "Joint"],
        ["Crohn disease", "Dermatitis", "Severe asthma", "RA synovium"],
    )
):
    a = p.panel("DEFG"[i], (45.75 * i, 75, 45.75, 54), title, (12.5 if i == 0 else 9, 9, 4, 12))
    x, y = points[l].T * (-1 if l == "Airway" else 1)
    r = u[u.cohort == l].iloc[0]
    c = colors[labels.index(l)]
    a.axvline(0, color="#aec0c8", lw=0.6, ls=":")
    a.axhline(0, color="#aec0c8", lw=0.6, ls=":")
    a.scatter(x, y, c=c, s=15, ec="white", lw=0.5, zorder=5)
    a.plot([x.min(), x.max()], [x.min() * r.r, x.max() * r.r], color="black", lw=0.9)
    a.set(
        xlabel="Marker balance",
        xlim=(-3.55, 3.55),
        ylim=(-3.6, 4.65),
        xticks=[-2, 0, 2],
        yticks=[-2, 0, 2],
    )
    if not i:
        a.set_ylabel("Program balance")
    a.text(
        0.5, 0.988, f"r = {r.r:.2f}   " + prob(r.q), transform=a.transAxes, va="top", ha="center"
    )
print([(k, np.min(v), np.max(v)) for k, v in points.items()])
t = read("Mean_shift")
names = ["Gut", "PsO 1", "PsO 2", "AD 1", "AD 2", "Airway", "Joint"]
for i, k in enumerate(["Local", "Early", "S100", "Tcell"]):
    a = p.panel(
        "HIJK"[i],
        (i * 45.75, 129, 45.75, 57),
        ["Local score", "Early response", "S100 response", "Cytotoxic RNA"][i],
        (14, 9, 3, 12),
    )
    a.set(
        yticks=range(7),
        yticklabels=names,
        ylim=(6.5, -0.5),
        xlabel="Site shift (SD)",
        xlim=(-1.43, 2.17),
        xticks=[-1, 0, 1, 2],
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.axvline(0, c="#7393ab", lw=0.65, ls="--")
    for j, r in enumerate(t[t.program == k].itertuples()):
        forest(a, j, r, colors[labels.index(r.cohort)], r.delta)
    print(k, t[t.program == k].lo.min(), t[t.program == k].hi.max())
a = p.panel("L", (0, 186, 77, 58), "Across eight studies", (28, 9, 4, 12))
a.set(
    yticks=range(7),
    yticklabels=[
        "Bias / balance",
        "Bias / S100",
        "Bias / cyt.",
        "Total / early",
        "Total / joint",
        "Total / S100",
        "Total / cyt.",
    ],
    ylim=(6.5, -0.5),
    xlabel="Mean correlation",
    xlim=(-0.79, 1.06),
    xticks=[-0.5, 0, 0.5, 1],
)
a.spines["left"].set_visible(False)
a.tick_params(axis="y", length=0)
a.axvline(0, lw=0.65, ls="--", color="#7393ab")
for j, r in enumerate(read("Regional_summary").itertuples()):
    forest(a, j, r, TEAL if j < 3 else PURPLE)
f = read("Renal_followup")
for i, (k, title, label) in enumerate(
    [
        ("incomplete", "Incomplete response", "Difference (pp)"),
        ("revisit", "Repeat biopsy", "RNA difference"),
    ]
):
    a = p.panel("MN"[i], (77 + 53 * i, 186, 53, 58), title, (17.8, 9, 3, 12))
    a.set(
        yticks=range(5),
        yticklabels=["CXCL", "Joint", "S100", "Cytotoxic", "Early"],
        ylim=(4.5, -0.5),
        xlabel=label,
    )
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.axvline(0, c="#7393ab", lw=0.65, ls="--")
    for j, r in enumerate(f[(f.contrast == "gap") & (f.outcome == k)].itertuples()):
        factor = 1 if i else 100
        a.plot([factor * r.lo, factor * r.hi], [j, j], c=BLUE, lw=1.4)
        a.scatter(factor * r.beta, j, c=BLUE, s=22, ec="white", lw=0.35, zorder=3)
    a.xaxis.set_major_locator(MaxNLocator(nbins=3))
p.save()
print(qa_pdf.audit("S42", Path("output"))[0])
