from follow import *
from himofig import *
from sklearn.metrics import roc_curve
import qa_pdf
from timing import partial

sheet = Page("S41", height=244)


def tab(k):
    return read(PUB / (k + ".tsv"))


def p(k, box, title, margin):
    return sheet.panel(k, box, title, margin)


def mark(a):
    a.axvline(0, color="#8BA4C6", lw=0.68, zorder=0)


def note(a, s):
    a.text(0.5, 1.04, s, transform=a.transAxes, ha="center", va="bottom")


def cat(a, labs):
    a.set(yticks=np.arange(len(labs)), yticklabels=labs, ylim=(len(labs) - 0.48, -0.53))
    a.tick_params(axis="y", length=0)


def forest(a, r, i, c, k="beta", star=True):
    x = r[k]
    a.errorbar(
        x,
        i,
        xerr=[[x - r.lo], [r.hi - x]],
        fmt="o",
        color=c,
        capsize=1.65,
        lw=1.1,
        markersize=3.7,
        mew=0.62,
    )
    if star and r.q < 0.05:
        a.annotate(
            "*",
            (r.hi, i),
            xytext=(4, -1.5),
            textcoords="offset points",
            ha="center",
            va="center",
            weight="bold",
        )


def legend(a, colors, names, ncol=None, y=1.035):
    handles = [
        mpl.lines.Line2D([], [], marker="o", linestyle="none", color=c, markersize=4.5)
        for c in colors
    ]
    a.legend(
        handles,
        names,
        loc="lower center",
        bbox_to_anchor=(0.5, y),
        ncol=ncol or len(names),
        handlelength=0.6,
        handletextpad=0.3,
        columnspacing=0.85,
        borderpad=0,
        borderaxespad=0,
    )


base, v = pd.read_pickle(Q / "paired.pkl")
f = v["PsO", 12]
w = v["PsO", 1]
# Baseline groups, trajectories and clinical improvement
colors = ["#E99482", "#F5C989", "#96CFBD", "#97BDE1"]
a = p("A", (0, 0, 56, 58), "Baseline groups", (14.5, 13, 3.8, 13))
cat(a, ["PsO", "Stable", "Acute"])
x0 = np.zeros(3)
counts = np.array([[sum(g.stratum == k) for k in strata] for g in base.values()])
for k, col, lab in zip(range(4), colors, strata):
    x = counts[:, k] / counts.sum(1) * 100
    a.barh(range(3), x, 0.64, left=x0, color=col, edgecolor="white", lw=0.7)
    for j in range(3):
        a.text(x0[j] + 0.5 * x[j], j, str(counts[j, k]), va="center", ha="center")
    a.text(
        0.5 * ((x0[0] + x[0] * 0.5) + (x0[1] + x[1] * 0.5)),
        1.05,
        lab,
        transform=a.get_xaxis_transform(),
        ha="center",
        va="bottom",
    )
    x0 += x
a.set(xlim=(0, 100), xticks=[0, 50, 100], xlabel="Participants (%)")
a = p("B", (56, 0, 44, 58), "Lesional skin", (12.5, 13, 2.5, 13))
a.axhline(f.local[f.high].min(), ls="--", lw=0.85, c="k")
for flag, col in [(0, BLUE), (1, RED)]:
    q = f.flag == flag
    y = np.c_[f.local[q], w.follow_local[q], f.follow_local[q]]
    a.plot([0, 1, 2], y.T, alpha=0.22 if not flag else 0.65, lw=0.63, c=col)
    a.plot([0, 1, 2], y.mean(0), "-o", lw=1.7, c=col, mec="white", mew=0.5)
a.set(
    xticks=[0, 1, 2],
    xticklabels=[0, 1, 12],
    yticks=[-4, -2, 0, 2],
    ylabel="Score (SD)",
    xlabel="Week",
)
legend(a, [RED, BLUE], ["HL", "Others"])
a = p("C", (100, 0, 41, 58), "Drug exposure", (11, 13, 3.6, 13))
cat(a, strata)
for j, k in enumerate(strata):
    s = f[f.stratum == k]
    n0 = int(s.arm.sum())
    x = n0 / len(s) * 100
    a.barh(j, x, 0.62, color=PURPLE, alpha=0.58)
    a.barh(j, 100 - x, 0.62, left=x, color=TEAL, alpha=0.62)
    for xo, txt in [(x / 2, str(n0)), (x + (100 - x) / 2, str(len(s) - n0))]:
        a.text(xo, j, txt, ha="center", va="center", color="black")
a.set(xticks=[0, 50, 100], xlim=(0, 100), xlabel="Patients (%)")
legend(a, [PURPLE, TEAL], ["Ada", "Ust"])
a = p("D", (141, 0, 42, 58), "PASI75", (10, 13, 4, 13))
cat(a, strata)
for j, k in enumerate(strata):
    s = f[f.stratum == k]
    r = st.binomtest(int(s.PASI75.sum()), len(s))
    lo, hi = r.proportion_ci()
    a.errorbar(
        100 * r.statistic,
        j,
        xerr=[[100 * (r.statistic - lo)], [100 * (hi - r.statistic)]],
        fmt="o",
        color=RED if j == 0 else BLUE,
        capsize=2,
        lw=1.15,
    )
a.set(xlim=(0, 100), xticks=[0, 50, 100], xlabel="Response (%)")
note(a, "P = 0.72")
# Fixed baseline strata versus separate programs
keys = ["Early", "S100clean", "Effector", "PASI"]
lbl = ["Early", "S100′", "Effector", "PASI"]
z = tab("outcomes").query("final==1 and family=='Primary'")
for i, (cohort, title) in enumerate(
    zip(cohorts, ["Psoriasis · week 12", "Stable COPD · day 15", "COPD flare · day 84"])
):
    a = p("EFG"[i], (61 * i, 58, 61, 58), title, (16, 13, 3, 13))
    cat(a, lbl[: 3 if i else 4])
    mark(a)
    h = z[z.cohort == cohort]
    for j, key in enumerate(keys[: 3 if i else 4]):
        for l, (model, c) in enumerate(zip(["HL vs others", "gap"], [RED, BLUE])):
            r = h[(h.outcome == key) & (h.comparison == model)].iloc[0]
            forest(a, r, j + (l - 0.5) * 0.34, c)
    a.set(xlim=(-3.5, 4), xticks=[-3, 0, 3], xlabel="Adjusted difference")
    legend(a, [RED, BLUE], ["HL vs others", "Rank gap"])
# Study-specific partial correlations of week 1 vs end-of-treatment changes
z = tab("tracking")
for i, title in enumerate(["E-MTAB-14509", "GSE117239", "GSE178228", "GSE201827"]):
    a = p("HIJK"[i], (45.75 * i, 116, 45.75, 59), title, (15.3, 13, 2, 13))
    cat(a, lbl[: 3 if i == 3 else 4])
    mark(a)
    studies = ["E-MTAB-14509", "GSE117239", "GSE178228"]
    if i < 3:
        h = z[z.cohort == studies[i]]
        tim = ["Week1", "End"]
    else:
        h = tab("late").rename(columns={"model": "predictor"})
        tim = ["Early", "Concurrent"]
    for j, key in enumerate(keys[: 3 if i == 3 else 4]):
        for l, (model, c) in enumerate(zip(tim, [BLUE, RED])):
            r = h[(h.endpoint == key) & (h.predictor == model)].iloc[0]
            forest(a, r, j + (l - 0.5) * 0.32, c, "r")
    a.set(xlim=(-0.55, 1.24), xticks=[-0.5, 0, 0.5, 1], xlabel="Partial r")
    legend(a, [BLUE, RED], ["W12" if i == 3 else "W1", ["W12", "W12", "W4", "W52"][i]])
# Timing contrasts, external clinical test and held-out classification
a = p("L", (0, 175, 49, 68), "Timing contrast", (15.5, 14, 3, 15))
cat(a, lbl)
mark(a)
z = tab("timing")
for j, key in enumerate(keys):
    for l, (name, c) in enumerate(zip(studies, [PURPLE, TEAL])):
        r = z[(z.endpoint == key) & (z.cohort == name)].iloc[0]
        forest(a, r, j + (l - 0.5) * 0.3, c)
a.set(xlim=(-0.39, 1.65), xticks=[0, 0.5, 1, 1.5], xlabel="Slope difference")
legend(a, [PURPLE, TEAL], ["H", "I"])
Rres = pd.read_pickle(Q / "residuals.pkl")
for i, tag in enumerate(["Week1", "End"]):
    a = p(
        "MN"[i], (49 + 43 * i, 175, 43, 68), ["Week 1 RNA", "Week 12 RNA"][i], (12.5, 14, 2.3, 15)
    )
    r = Rres["GSE117239", "PASI", tag]
    x = r.x
    y = r.y
    a.scatter(
        x, y, s=11, linewidths=0.23, edgecolors="white", c=np.where(r.arm, PURPLE, TEAL), alpha=0.85
    )
    line = np.polyfit(x, y, 1)
    q = np.linspace(x.min(), x.max())
    a.plot(q, np.polyval(line, q), c="k", lw=0.9)
    note(a, f"r = {x.corr(y):.3f}")
    a.set(
        xlim=(-5.25, 4.15),
        xticks=[-4, 0, 4],
        ylim=(-10, 20),
        yticks=[-10, 0, 10, 20],
        ylabel="PASI residual",
        xlabel="Skin residual",
    )
a = p("O", (135, 175, 48, 68), "PASI75 test", (13, 14, 3, 15))
z = pd.read_pickle(Q / "predictions.pkl")["PASI75"]
a.plot([0, 1], [0, 1], color="black", lw=0.7, ls="--")
for m, c in zip(["Clinical", "Week1"], [BLUE, RED]):
    fpr, tpr, _ = roc_curve(z.PASI75, z[m])
    a.plot(fpr, tpr, c=c, lw=1.25)
a.set(
    xlim=(-0.02, 1.02),
    ylim=(-0.02, 1.02),
    xticks=[0, 0.5, 1],
    yticks=[0, 0.5, 1],
    xlabel="1 − specificity",
    ylabel="Sensitivity",
)
legend(a, [BLUE, RED], ["Base", "+ RNA"])
sheet.save()
issues, docs, images = qa_pdf.audit("S41", sheet.dir.parent)
(Q / "checks.json").write_text(
    json.dumps(dict(issues=issues, docs=docs, images=images), indent=2, default=str)
)
print(issues)
