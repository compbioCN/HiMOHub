from project import *
from himofig import *
import qa_pdf

sheet = Page("S38", height=241)


def tab(k):
    return read(P / (k + ".tsv"))


def pan(k, box, title, margin):
    return sheet.panel(k, box, title, margin)


def txt(a, x, y, s, **kw):
    return a.text(x, y, s, transform=a.transAxes, **kw)


def mark(a, tau=0):
    a.axvline(tau, color="#7898B3", lw=0.72, zorder=0)


def forest(a, r, i, c, key="estimate", symbol="o", star=True):
    x = getattr(r, key)
    a.errorbar(
        x,
        i,
        xerr=[[x - r.lo], [r.hi - x]],
        fmt=symbol,
        capsize=1.5,
        color=c,
        elinewidth=1.05,
        markeredgewidth=0.62,
        markersize=3.7,
    )
    if star and r.q < 0.05:
        s = 1 if x > 0 else -1
        a.annotate(
            "*",
            xy=(r.hi if s > 0 else r.lo, i),
            xytext=(s * 3.9, -1.3),
            textcoords="offset points",
            weight="bold",
            ha="center",
            va="center",
        )


def categorical(a, labels):
    a.set_yticks(range(len(labels)), labels)
    a.set_ylim(len(labels) - 0.58, -0.45)
    a.tick_params(axis="y", length=0)


def legend(a, colors, names, y=1.045):
    handles = [
        mpl.lines.Line2D([], [], marker="o", linestyle="none", color=c, markersize=4.25)
        for c in colors
    ]
    a.legend(
        handles,
        names,
        loc="lower center",
        bbox_to_anchor=(0.5, y),
        ncol=len(names),
        handlelength=0.6,
        handletextpad=0.3,
        columnspacing=0.75,
        borderpad=0,
        borderaxespad=0,
    )


def reg(a, x, y, colors):
    a.scatter(x, y, s=11, linewidths=0.26, edgecolor="white", c=colors, alpha=0.86)
    p = np.polyfit(x, y, 1)
    q = np.linspace(min(x), max(x))
    a.plot(q, np.polyval(p, q), color="k", lw=0.85)


def note(a, t):
    txt(a, 0.5, 1.03, t, ha="center", va="bottom")


d = pd.read_pickle("anchors.pkl")
visits = tab("visits38")
cr = tab("rna_change")
for i, (key, site) in enumerate(
    [("Axis", "skin"), ("Axis", "blood"), ("Ratio", "skin"), ("Ratio", "blood")]
):
    label = "Axis" if key == "Axis" else "T ratio"
    a = pan("ABCD"[i], (i * 45.75, 0, 45.75, 61), label + " in " + site, (12, 13, 3, 13))
    t = "PsO " + site
    Y, U, arm = d[t]
    v = Y[key]
    c = RED if site == "skin" else BLUE
    x = np.arange(3)
    a.axhline(0, color="#7690A0", lw=0.6)
    a.plot(x, v.values.T, alpha=0.24, c=c, lw=0.55)
    a.scatter(np.tile(x, len(v)), v.values.flatten(), color=c, s=4, alpha=0.4, linewidths=0)
    r = visits[(visits.site == t) & (visits.feature == key)]
    a.errorbar(
        x,
        r["mean"],
        yerr=np.vstack([r["mean"] - r.lo, r.hi - r["mean"]]),
        fmt="o-",
        lw=1.5,
        markersize=4.3,
        c="k",
        capsize=2,
        mec="white",
        mew=0.55,
    )
    a.set(
        xticks=x,
        xticklabels=[0, 1, 12],
        ylim=(-5.3, 4.1),
        yticks=[-4, -2, 0, 2, 4],
        xlim=(-0.14, 2.14),
        xlabel="Week",
        ylabel="Score (SD)",
    )
    q = cr[(cr.tissue == t) & (cr.feature == key) & (cr.week == 12)].q.iloc[0]
    note(a, "q < 0.001" if q < 0.001 else f"q = {q:.3f}")


def change(site, key):
    vals = d["PsO " + site][0][key]
    return vals[12] - vals[0]


for j, key in enumerate(["Axis", "Ratio"]):
    a = pan(
        "EF"[j], (j * 45.75, 61, 45.75, 59), ["Axis changes", "T ratio changes"][j], (12, 13, 3, 12)
    )
    x, y = change("blood", key), change("skin", key)
    a.axhline(0, c="#AEC3D5", lw=0.7, zorder=0)
    mark(a)
    reg(a, x, y, np.where(arm == "adalimumab", PURPLE, TEAL))
    a.set(xlabel="Blood change", ylabel="Skin change")
    r = tab("psoriasis").query("feature==@key and week==12").iloc[0]
    note(a, f"r = {r.rho:.2f}, q = {r.q:.2f}".replace("-", "−"))
a = pan("G", (91.5, 61, 45.75, 59), "Skin minus blood", (14, 14, 3, 12))
t = tab("skin_gap")
categorical(a, ["Axis", "T ratio", "IFN"])
mark(a)
for j, key in enumerate(["Axis", "Ratio", "IFN"]):
    for l, r in enumerate(t[t.feature == key].itertuples()):
        forest(a, r, j + (l - 0.5) * 0.29, [GOLD, RED][l], key="gap")
a.set(xlim=(-3.12, 0.65), xticks=[-3, -2, -1, 0], xlabel="Gap (SD)")
legend(a, [GOLD, RED], ["W1", "W12"])
a = pan("H", (137.25, 61, 45.75, 59), "Treatment arms", (14, 14, 3, 12))
mark(a)
t = tab("arm_gap").query("week==12")
categorical(a, ["Axis", "T ratio", "IFN"])
for j, key in enumerate(["Axis", "Ratio", "IFN"]):
    for l, r in enumerate(t[t.feature == key].itertuples()):
        forest(a, r, j + (l - 0.5) * 0.29, [PURPLE, TEAL][l], key="gap")
legend(a, [PURPLE, TEAL], ["Ada", "Ust"])
a.set(xlim=(-3.44, 0.22), xticks=[-3, -2, -1, 0], xlabel="Gap at week 12")
# IBD matched histological benchmarks
for j, (dx, col) in enumerate([("CD", PURPLE), ("UC", TEAL)]):
    a = pan("IJ"[j], (j * 45.75, 120, 45.75, 60), dx + " histology", (12, 13, 3, 13))
    h = pd.read_pickle("histo.pkl").query("dx==@dx")
    reg(a, h.ratio, h["hist"], col)
    a.set(
        xlim=(-1.83, 1.83),
        ylim=(-2.1, 2.54),
        xticks=[-1, 0, 1],
        yticks=[-2, -1, 0, 1, 2],
        xlabel="T ratio residual",
        ylabel="Histology residual",
    )
    r = (
        tab("histology")
        .query('endpoint=="pathology" and dx==@dx and markers and feature=="Ratio"')
        .iloc[0]
    )
    note(a, f"n = {r.n}, q = {r.q:.3f}")
a = pan("K", (91.5, 120, 45.75, 60), "Marker sets", (15, 14, 4, 13))
mark(a)
t = tab("hist_markers")
categorical(a, ["Treg", "MAIT"])
for j, key in enumerate(["Treg", "MAIT"]):
    for l, r in enumerate(t[t.feature == key].itertuples()):
        forest(a, r, j + (l - 0.5) * 0.28, [PURPLE, TEAL][l])
a.set(xlim=(-0.71, 1.28), xticks=[-0.5, 0, 0.5, 1], xlabel="Histology slope")
legend(a, [PURPLE, TEAL], ["CD", "UC"])
a = pan("L", (137.25, 120, 45.75, 60), "Endoscopy", (12, 14, 3, 13))
mark(a)
t = tab("histology").query('endpoint=="endoscopy"')
categorical(a, ["CD", "UC"])
for j, key in enumerate(["CD", "UC"]):
    for l, r in enumerate(t[t.dx == key].itertuples()):
        forest(a, r, j + (l - 0.5) * 0.28, [BLUE, RED][l])
legend(a, [BLUE, RED], ["Axis", "T ratio"])
a.set(xlim=(-0.73, 0.96), xticks=[-0.5, 0, 0.5], xlabel="Endoscopy slope")
# Outcomes of three clinical cohorts
t = tab("activity")
for i, (test, title) in enumerate(
    [
        ("Baseline", "Baseline activity"),
        ("Initial", "Baseline vs change"),
        ("Change", "Concurrent change"),
    ]
):
    a = pan("MNO"[i], (i * 46, 180, 46, 61), title, (15, 15, 3, 13))
    mark(a)
    categorical(a, ["Skin", "Blood", "Colon", "Joint"])
    u = t[(t.measure == test) & (t.week != 1)]
    for j, l in enumerate(["PsO skin", "PsO blood", "UC colon", "RA joint"]):
        for k, r in enumerate(u[u.tissue == l].itertuples()):
            forest(a, r, j + (k - 0.5) * 0.29, [BLUE, RED][k])
    a.set(xlim=(-1.12, 0.85), xticks=[-1, -0.5, 0, 0.5], xlabel="Activity slope")
    legend(a, [BLUE, RED], ["Axis", "T ratio"])
a = pan("P", (138, 180, 45, 61), "UC trial", (14, 12, 3, 13))
mark(a)
u = tab("uc_control").query("outcome!='Mayo'")
categorical(a, ["Axis", "T ratio", "IFN"])
for j, r in enumerate(u.itertuples()):
    forest(a, r, j, TEAL)
note(a, "42 vs 23")
a.set(xlim=(-0.55, 0.81), xticks=[-0.5, 0, 0.5], xlabel="Drug − placebo")
sheet.save()
issues, docs, images = qa_pdf.audit("S38", sheet.dir.parent)
(H / "checks38.json").write_text(
    json.dumps(dict(issues=issues, docs=docs, images=images), indent=2, default=str)
)
print(issues)
