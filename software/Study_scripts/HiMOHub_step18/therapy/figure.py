from collect import *
from himofig import *
import qa_pdf

sheet = Page("F8", height=245)


def tab(k):
    return read(P / (k + ".tsv"))


def pan(k, box, title, margin):
    return sheet.panel(k, box, title, margin)


def txt(a, x, y, s, **kw):
    return a.text(x, y, s, transform=a.transAxes, **kw)


def mark(a, tau=0):
    a.axvline(tau, color="#7898B3", lw=0.72, zorder=0)


def forest(a, r, i, c, key="estimate", symbol="o", star=True):
    x = r[key] if isinstance(r, pd.Series) else getattr(r, key)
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


from matplotlib.colors import LinearSegmentedColormap

d = pd.read_pickle("private.pkl")
b0, l0, b, l = d["PsO", 12]
b1, l1 = d["PsO", 1][2:]
v = l - l0
t = b - b0
colors = np.where(l0.Drug == 1, PURPLE, TEAL)
titles = ["Four in skin", "Four in blood", "IFN axis in skin", "IFN axis in blood"]
for i, (a0, a1, a2, k) in enumerate(
    [(l0, l1, l, "Four"), (b0, b1, b, "Four"), (l0, l1, l, "Axis"), (b0, b1, b, "Axis")]
):
    a = pan("ABCD"[i], (45.75 * i, 0, 45.75, 58), titles[i], (12.5, 12, 3, 12))
    x = np.arange(3)
    w = np.c_[a0[k], a1[k], a2[k]]
    c = RED if i % 2 == 0 else BLUE
    a.axhline(0, color="#9BB5C4", lw=0.6)
    a.plot(x, w.T, c=c, lw=0.55, alpha=0.28)
    a.scatter(np.tile(x, len(w)), w.flatten(), s=4, c=c, alpha=0.42, lw=0)
    a.errorbar(
        x,
        w.mean(0),
        yerr=st.sem(w, 0) * st.t.ppf(0.975, 59),
        fmt="o-",
        lw=1.45,
        ms=4.2,
        c="k",
        capsize=2,
        mec="white",
        mew=0.5,
    )
    a.set(
        xticks=x,
        xticklabels=[0, 1, 12],
        ylim=(-10, 4) if i < 2 else (-4.5, 4.5),
        yticks=[-9, -6, -3, 0, 3] if i < 2 else [-4, -2, 0, 2, 4],
        xlim=(-0.13, 2.13),
        xlabel="Week",
        ylabel="Score (SD)",
    )
    h = tab("shifts").query("cohort=='PsO' and time==12 and key==@k")
    r = h[h.side == ("Local" if i % 2 == 0 else "Blood")].iloc[0]
    note(a, "q < 0.001" if r.q < 0.001 else f"q = {r.q:.2f}")
# Paired individual and group responses
a = pan("E", (0, 58, 46, 61), "Four markers", (12, 13, 3, 12))
mark(a)
a.axhline(0, c="#A8BFC8", lw=0.68)
reg(a, t.Four, v.Four, colors)
a.set(
    xlabel="Blood change",
    ylabel="Skin change",
    xticks=[-3, 0, 3],
    yticks=[-8, -4, 0],
    ylim=(-8.95, 1.2),
)
note(a, "r = −0.11, q = 0.96")
keys = ["Four", "Early", "S100", "Axis", "Ratio", "Effector", "M"]
labels = ["Four", "Early", "S100", "Axis", "T ratio", "Effector", "Myeloid"]
for j, key in enumerate(["gap", "correlation"]):
    a = pan(
        "FG"[j],
        (46 + 47 * j, 58, 47, 61),
        ["Skin minus blood", "Matched changes"][j],
        (15, 13, 3, 12),
    )
    categorical(a, labels)
    mark(a)
    z = tab(key).query("cohort=='PsO' and time==12").set_index("key")
    for i, k in enumerate(keys):
        forest(a, z.loc[k], i, [RED, BLUE][j], key="r" if j else "mean")
    if j:
        a.set(xlim=(-0.59, 0.62), xticks=[-0.5, 0, 0.5], xlabel="Partial r")
    else:
        a.set(xlim=(-5.85, 1.12), xticks=[-5, -2.5, 0], xlabel="Gap (SD)")
    note(a, "Week 12")
a = pan("H", (140, 58, 43, 61), "Treatment arms", (13, 13, 3, 12))
z = tab("arm").query("time==12")
mark(a)
categorical(a, ["Four", "Early", "S100", "Axis", "T ratio"])
for i, k in enumerate(keys[:5]):
    for j, r in enumerate(z[z.key == k].itertuples()):
        forest(a, r, i + (j - 0.5) * 0.27, [PURPLE, TEAL][j], key="mean")
a.set(xlim=(-7.1, 0.3), xticks=[-6, -3, 0], xlabel="Gap (SD)")
legend(a, [PURPLE, TEAL], ["Ada", "Ust"])
# Residual correlations at week 12
z = pd.read_pickle("resid.pkl").query("cohort=='PsO' and time==12")
for j, (k, r) in enumerate([("Four", "S100clean"), ("Early", "S100")]):
    a = pan("IJ"[j], (j * 45, 119, 45, 62), ["Four and S100", "Early and S100"][j], (12, 13, 3, 13))
    u = z[(z.panel == k) & (z.partner == r)]
    reg(a, u.x, u.y, colors)
    a.set(xlabel=k + " residual", ylabel=("S100′" if j == 0 else "S100") + " residual")
    note(a, "r = %.2f, q < 0.001" % u.x.corr(u.y))
a = pan("K", (90, 119, 48, 62), "Marker pairs", (15, 14, 3, 13))
mark(a)
categorical(a, ["Early", "S100′", "Effector"])
z = tab("contrast").query("cohort=='PsO' and time==12 and mode=='Markers'")
for i, k in enumerate(["Early", "S100clean", "Effector"]):
    for j, r in enumerate(z[(z.target == k) & (z.effect != "Difference")].itertuples()):
        forest(a, r, i + (j - 0.5) * 0.28, [RED, BLUE][j], key="beta")
a.set(xlim=(-0.32, 1.24), xticks=[0, 0.5, 1], xlabel="Skin slope")
legend(a, [RED, BLUE], ["8/12", "9/10"])
a = pan("L", (138, 119, 45, 62), "COPD sputum", (13, 13, 3, 13))
mark(a)
z = tab("conditional").query(
    "panel=='Early' and partner=='S100' and model=='Markers' and cohort!='PsO'"
)
categorical(a, ["S 1", "S 7", "S 15", "A 12", "A 28", "A 84"])
for i, r in enumerate(z.itertuples()):
    forest(a, r, i, BLUE if r.cohort == "Stable" else RED, key="r")
a.set(xlim=(-0.66, 1.24), xticks=[-0.5, 0, 0.5, 1], xlabel="Partial r")
note(a, "Early and S100")
# Independent validation
a = pan("M", (0, 181, 46, 64), "Skin trial", (16, 14, 3, 14))
mark(a)
z = tab("placebo").set_index("key")
sel = ["Four", "Early", "S100", "S100clean", "Effector", "M"]
categorical(a, ["Four", "Early", "S100", "S100′", "Effector", "Myeloid"])
for i, k in enumerate(sel):
    forest(a, z.loc[k], i, PURPLE, key="diff")
a.set(xlim=(-3.34, 0.8), xticks=[-3, -2, -1, 0], xlabel="Sec − placebo")
note(a, "38 vs 24")
a = pan("N", (46, 181, 47, 64), "Myeloid markers", (15, 14, 3, 14))
mark(a)
z = tab("myeloid_gap")
categorical(a, ["Four", "Early", "S100", "Effector"])
for i, k in enumerate(["Four", "Early", "S100", "Effector"]):
    for j, r in enumerate(z[z.panel == k].itertuples()):
        forest(a, r, i + (j - 0.5) * 0.31, [PURPLE, TEAL][j], key="mean")
a.set(xlim=(-6, 0.32), xticks=[-6, -3, 0], xlabel="Score − myeloid")
legend(a, [PURPLE, TEAL], ["RCT", "Paired"])
a = pan("O", (93, 181, 43, 64), "Skin cohorts", (12, 14, 3, 14))
mark(a)
z = tab("trial_links").query('panel=="Four"')
categorical(a, ["Mix", "Sec", "Pbo", "Ixe"])
for i, k in enumerate(["PsO", "A1073", "A1074", "B124"]):
    for j, r in enumerate(z[z.source == k].itertuples()):
        forest(a, r, i + (j - 0.5) * 0.32, [TEAL, RED][j], key="r")
a.set(xlim=(-0.24, 1.15), xticks=[0, 0.5, 1], xlabel="Partial r")
legend(a, [TEAL, RED], ["S100′", "Early"])
a = pan("P", (136, 181, 47, 64), "Psoriasis activity", (15, 14, 3, 14))
mark(a)
z = tab("clinical").query("time==12 and model=='Change'").set_index("key")
categorical(a, ["Four", "Early", "S100", "Axis", "T ratio", "Effector"])
for i, k in enumerate(keys[:6]):
    forest(a, z.loc[k], i, BLUE, key="beta")
a.set(xlim=(-0.29, 0.68), xticks=[-0.2, 0, 0.3, 0.6], xlabel="PASI slope")
note(a, "Week 12")
sheet.save()
issues, docs, images = qa_pdf.audit("F8", sheet.dir.parent)
(H / "checks.json").write_text(
    json.dumps(dict(issues=issues, docs=docs, images=images), indent=2, default=str)
)
print(issues)
