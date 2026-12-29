from himofig import *

sys.path.insert(0, str(HERE / "agents29"))
import science as s
from matplotlib.patches import FancyArrowPatch, Ellipse, Rectangle, Circle

D = HERE / "review/public"


def read(k):
    return pd.read_csv(D / ("Agent29_" + k + ".tsv"), sep="\t")


scores = read("scores")
paired = read("pairs")
tasks = read("tasks")
modes = ["rules", "team", "single"]
labels = ["Rules", "Four roles", "Single"]
cl = [GOLD, PURPLE, TEAL]


def vals(scope):
    return scores.loc[scores.scope == scope].set_index("mode").loc[modes]


def simple(ax):
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.tick_params(axis="y", length=0)


def forest(ax, y, box, c):
    ax.plot([box.lo, box.hi], [y, y], lw=1.4, c=c)
    ax.scatter([box.mean_r], [y], s=28, c=c, edgecolors="black", linewidth=0.4, zorder=4)


def noaxis(ax):
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)


from f9v2.draw9 import main as draw_f9

draw_f9()
p = Page("S95", 210)
a = p.panel("A", (0, 0, 100, 84), "Correct tasks by question type", (27, 11, 3, 14))
sc = ["cohort", "literature", "integration", "recompute", "contrast", "limits"]
y = np.arange(6)[::-1]
v = np.array([vals(k).correct.values for k in sc])
a.imshow(
    v,
    aspect="auto",
    cmap=mpl.colors.LinearSegmentedColormap.from_list("fill", ["#fff", "#c9e6ed", "#64bcad"]),
    vmin=8,
    vmax=20,
)
for i in range(6):
    for j in range(3):
        a.text(j, i, str(v[i, j]) + "/20", ha="center", va="center")
a.set_xticks(range(3), labels)
a.set_yticks(range(6), ["Atlas", "Literature", "Integration", "Recompute", "Contrast", "Limits"])
a.tick_params(length=0)
a = p.panel("B", (101, 0, 82, 84), "Language and task length", (23, 12, 5, 17))
simple(a)
for i, (m, c) in enumerate(zip(modes, cl)):
    for j, k in enumerate(["en", "zh", "One step", "Multiple steps"]):
        r = vals(k).loc[m]
        y = 3 - j + (0.17 - i * 0.17)
        a.plot([r.lo * 100, r.hi * 100], [y, y], lw=1.2, c=c)
        a.scatter(
            r.accuracy * 100,
            y,
            s=23,
            c=c,
            edgecolor="k",
            lw=0.3,
            label=labels[i] if j == 0 else None,
        )
a.set_yticks(range(4), ["Multiple", "One step", "Chinese", "English"])
a.set_ylim(-0.48, 4.1)
a.set_xlim(20, 103)
a.set_xlabel("Correct tasks (%)", size=10)
a.legend(
    loc="upper left",
    ncol=3,
    bbox_to_anchor=(-0.41, 1.07),
    columnspacing=0.6,
    handletextpad=0.06,
    handlelength=0.9,
)
a = p.panel("C", (0, 85, 94, 61), "Paired outcomes", (28, 17, 3, 12))
simple(a)
for j, (c, k, label) in enumerate(
    zip(
        [TEAL, BLUE, PURPLE, GOLD],
        ["wins", "both", "losses", "neither"],
        ["First", "Both", "Second", "Neither"],
    )
):
    for i, r in enumerate(paired.itertuples()):
        x = sum(getattr(r, v) for v in ["wins", "both", "losses", "neither"][:j])
        w = getattr(r, k)
        a.barh(
            2 - i,
            w,
            left=x,
            color=mpl.colors.to_rgba(c, 0.69),
            height=0.72,
            label=label if i == 0 else None,
        )
        if w:
            a.text(x + w / 2, 2 - i, str(w), ha="center", va="center")
a.set_xlim(0, 120)
a.set_xticks([0, 30, 60, 90, 120])
a.set_yticks([2, 1, 0], ["Single / four", "Single / rules", "Four / rules"])
a.legend(ncol=4, bbox_to_anchor=(1, 1.28), loc="upper right", columnspacing=0.7, handlelength=0.8)
a.set_xlabel("Tasks", size=10)
a = p.panel("D", (95, 85, 88, 61), "Failed tasks", (17, 14, 3, 15))
for i, r in enumerate(vals("Overall").itertuples()):
    a.bar(i, r.invalid, color=PURPLE, label="Invalid plan" if not i else None)
    a.bar(i, r.mismatch, bottom=r.invalid, color=GOLD, label="Mismatch" if not i else None)
a.legend(
    ncol=2, bbox_to_anchor=(0.5, 1.21), loc="upper center", columnspacing=0.8, handlelength=1.1
)
a.set_xticks(range(3), labels)
a.set_ylim(0, 50)
a.set_ylabel("Tasks", size=10)
for j, (k, title, yl) in enumerate(
    [
        ("seconds", "Time per task", "Seconds"),
        ("input", "Prompt length", "Input tokens"),
        ("output", "Generated output", "Output tokens"),
    ]
):
    ax = p.panel("EFG"[j], (j * 61, 147, 61, 63), title, (17 if j != 1 else 18, 10, 4, 14))
    for i, (m, c) in enumerate(zip(modes[1:], cl[1:])):
        v = tasks.loc[tasks["mode"] == m, k].values.astype(float)
        ax.scatter(
            np.random.default_rng(87).uniform(-0.2, 0.2, len(v)) + i, v, c=c, alpha=0.6, lw=0, s=7
        )
        ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, c="black", lw=1.5)
    ax.set_xticks([0, 1], ["Four roles", "Single"])
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylabel(yl, size=10)
    ax.set_ylim(bottom=0)
    if k == "input":
        ax.set_yticks([0, 2500, 5000, 7500])
p.save()
