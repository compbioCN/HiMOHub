from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import qa_pdf

D = HERE / "return27"
P = D / "private"
O = D / "public"
A = pd.read_table(O / "Return27_adjusted.tsv")
M = pd.read_table(O / "Return27_effects.tsv")
S = pd.read_pickle(P / "snap.pkl")
R = pd.read_pickle(P / "audit.pkl")
p = Page("S79", 242)
rng = np.random.default_rng(274)


def row(tag, j, t, title, pad):
    w = 61
    return p.panel(tag, (j * w, t, w, 56), title, pad)


def scatter(a, y, x, c):
    y = np.array(y)
    a.scatter(
        x + rng.uniform(-0.21, 0.21, len(y)),
        y,
        edgecolors="white",
        linewidths=0.35,
        s=14 if len(y) < 36 else 8,
        color=c,
        alpha=0.88,
    )
    a.plot([x - 0.25, x + 0.25], [y.mean()] * 2, color="k", lw=1.45)


def forest(a, f, xs, lab, colors, ratio=False, xlabel="Difference (SD)", ticks=None):
    v = 1 if ratio else 0
    a.axvline(v, ls=(0, (2.4, 2.2)), color="#657883", lw=0.8)
    for j, (item, c) in enumerate(zip(xs, colors)):
        r = f[(f.contrast == item[0]) & (f.feature == item[1])].iloc[0]
        a.plot([r.lo, r.hi], [j, j], color=c, lw=1)
        a.scatter(
            r.beta,
            j,
            s=15,
            facecolor=c if r.q < 0.05 else "w",
            edgecolors=c,
            linewidths=1,
            zorder=3,
        )
    a.set_ylim(len(xs) - 0.55, -0.52)
    a.set_yticks(range(len(xs)), lab)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    if ratio:
        a.set_xscale("log")
        a.minorticks_off()
    if ticks:
        a.set_xticks(ticks, [str(i).replace("-", "−") for i in ticks])
    a.set_xlabel(xlabel)


def note(a, s):
    a.text(0.5, 1.025, s, ha="center", va="bottom", transform=a.transAxes)


def vals(lbl, feat):
    data, x = S[lbl]
    return [data.loc[x.Event == i, feat].values for i in [0, 1]]


a = row("A", 0, 0, "Nasal disease history", (13, 13, 4, 11))
v, w = vals("Nasal Inactive vs never", "Skin transfer")
u = vals("Nasal Active vs never", "Skin transfer")[1]
for j, (y, c) in enumerate(zip([v, w, u], [TEAL, PURPLE, RED])):
    scatter(a, y, j, c)
note(a, "Prior vs never   q = 0.016")
a.set_xticks(range(3), ["Never\n9", "Prior\n13", "Active\n10"])
a.set_xlim(-0.52, 2.52)
a.set_ylabel("Skin score (SD)")
a = row("B", 1, 0, "Skin score in nasal GPA", (20, 13, 4, 12))
forest(
    a,
    pd.concat([M, A]),
    [
        (g, "Skin transfer")
        for g in ["Nasal Inactive vs never", "GPA with age and sex", "GPA with clinical adjustment"]
    ],
    ["Crude", "Age, sex", "Clinical"],
    [PURPLE] * 3,
    ticks=[0, 1, 2],
)
note(a, "Prior vs never")
a = row("C", 2, 0, "Esophageal recurrence", (11, 13, 4, 11))
d = S["Esophagus high vs low"]
for j, k in enumerate(["Gut transfer", "Matrix shift", "Type 2"]):
    scatter(a, d[k], j, [TEAL, PURPLE, RED][j])
a.axhline(0, c="#657883", lw=0.8, ls="--")
a.set_ylabel("High − low (SD)")
a.set_xticks(range(3), ["Gut", "Matrix", "Type 2"])
a.set_xlim(-0.5, 2.5)
note(a, "10 pairs   q < 0.04")
a = p.panel("D", (0, 56, 183, 74), "Tissue RNA contrasts", (39, 10, 3, 28))
features = [
    "Gut transfer",
    "Skin transfer",
    "Airway transfer",
    "Gland",
    "Keratin response",
    "Defense",
    "Barrier",
    "Basal",
    "Type 2",
    "Eosinophils",
    "Myeloid activation",
    "Adhesion",
    "Junctions",
    "Myeloid",
    "Plasma",
    "Interferon",
    "CXCL9/10",
    "Collagen",
    "Fibroblast activation",
    "Inflammatory decline",
    "Matrix shift",
]
labels = [
    "Gut score",
    "Skin score",
    "Airway score",
    "Gland",
    "Keratins",
    "Defense",
    "Barrier",
    "Basal",
    "Type 2",
    "Eosinophils",
    "Myeloid act.",
    "Adhesion",
    "Junctions",
    "Myeloid",
    "Plasma",
    "IFN",
    "CXCL9/10",
    "Collagen",
    "ECM RNA",
    "Decline",
    "Matrix",
]
select = [
    "Nasal Inactive vs never",
    "Nasal Active vs never",
    "Esophagus high vs low",
    "First cold",
    "During illness",
    "Within child",
    "Before later illness",
    "Change to later illness",
]
ylab = [
    "Prior nasal GPA",
    "Active nasal GPA",
    "High vs low eos.",
    "First cold",
    "Acute illness",
    "Within child",
    "Before illness",
    "Change to illness",
]
v = M.pivot(index="contrast", columns="feature", values="beta").loc[select, features]
qs = M.pivot(index="contrast", columns="feature", values="q").loc[select, features]
cm = LinearSegmentedColormap.from_list("change", [BLUE, "#9FC4D7", "white", "#F5AD93", RED])
cm.set_bad("#DFE5EF")
im = a.imshow(v, vmin=-2, vmax=2, cmap=cm, aspect="auto", interpolation="nearest")
y, x = np.where(qs < 0.05)
a.scatter(x, y, c="black", s=6, lw=0)
y, x = np.where(qs.isna())
a.scatter(x, y, c="black", marker="x", s=8, lw=0.6)
a.set_yticks(range(len(select)), ylab)
a.set_xticks(range(len(labels)), labels, rotation=55, ha="right", rotation_mode="anchor")
for k in [2.5, 10.5, 18.5]:
    a.axvline(k, color="white", lw=1.5)
for k in [1.5, 2.5, 3.5, 5.5]:
    a.axhline(k, color="white", lw=1.4)
a.tick_params(length=0)
a.spines[:].set_visible(False)
ca = p.sub((123, 58, 26, 2.3))
bar = p.fig.colorbar(im, cax=ca, orientation="horizontal", ticks=[-2, 0, 2])
bar.outline.set_visible(False)
bar.ax.tick_params(length=0, pad=0)
ca.text(-0.13, 0.5, "Difference (SD)", transform=ca.transAxes, va="center", ha="right")
ca.text(1.35, 0.5, "•  q < 0.05", transform=ca.transAxes, va="center")
a = row("E", 0, 130, "First respiratory illness", (12, 12, 4, 11))
for j, v in enumerate(vals("First cold", "Fibroblast activation")):
    scatter(a, v, j, [TEAL, RED][j])
a.set_xlim(-0.55, 1.55)
a.set_xticks([0, 1], ["Cold\n72", "Exacerbation\n29"])
a.set_ylabel("ECM score (SD)")
note(a, "MUPPITS-1   q = 0.122")
a = row("F", 1, 130, "Acute RNA in asthma", (18, 12, 4, 12))
gs = ["ECM panel", "No POSTN", "FAP", "POSTN", "CTHRC1", "TNC"]
forest(
    a,
    A,
    [("Illness adjusted", j) for j in gs],
    ["ECM", "Subset", *gs[2:]],
    [PURPLE, TEAL] + [BLUE] * 4,
    ticks=[0, 0.5, 1],
)
note(a, "MUPPITS-2")
a = row("G", 2, 130, "ECM signal by treatment", (25, 12, 4, 12))
cs = ["During illness on Placebo", "During illness on Mepolizumab", "Within child"]
forest(
    a,
    M,
    [(g, "Fibroblast activation") for g in cs],
    ["Placebo", "Mepolizumab", "Within child"],
    [BLUE, PURPLE, TEAL],
    ticks=[0, 0.5, 1, 1.5],
)
note(a, "Interaction P = 0.30")
a = row("H", 0, 186, "At randomization", (22, 12, 4, 12))
gs = ["Type 2", "Eosinophils", "Fibroblast activation", "Myeloid", "Matrix shift", "Skin transfer"]
forest(
    a,
    M,
    [("At randomization", g) for g in gs],
    ["Type 2", "Eosinophils", "ECM RNA", "Myeloid", "Matrix", "Skin score"],
    [BLUE] * 6,
    True,
    "Rate ratio per SD",
    [0.8, 1, 1.3],
)
note(a, "279 children")
a = row("I", 1, 186, "From week 8 to illness", (12, 13, 5, 12))
x, xm = S["Before later illness"]
y, ym = S["Change to later illness"]
for j, c in enumerate([TEAL, RED]):
    sel = xm.Event == j
    a1 = x.loc[sel, "Matrix shift"]
    b1 = y.loc[sel, "Matrix shift"] + a1
    offs = 0.13 * (j - 0.5)
    a.plot([0 + offs, 1 + offs], np.array([a1, b1]), c=c, lw=0.65, alpha=0.35)
    a.plot([0 + offs, 1 + offs], [a1.mean(), b1.mean()], "o-", lw=1.7, color=c)
a.set_xlim(-0.19, 1.19)
a.set_ylabel("Matrix score (SD)")
a.set_xticks([0, 1], ["Week 8", "Illness"])
a.legend(
    [Line2D([0], [0], c=c, lw=1.8) for c in [TEAL, RED]],
    ["Cold", "Exacerbation"],
    loc="lower center",
    bbox_to_anchor=(0.5, 1.0),
    ncol=2,
    columnspacing=0.7,
    handlelength=0.8,
    borderpad=0,
)
a = row("J", 2, 186, "Matrix score by visit", (22, 12, 4, 12))
forest(
    a,
    pd.concat([M, A]),
    [
        (g, "Matrix shift")
        for g in ["Before later illness", "Change to later illness", "Illness with week 8"]
    ],
    ["Week 8", "Change", "Adjusted"],
    [BLUE, RED, RED],
    ticks=[-1, 0, 1, 2, 3],
)
note(a, "38 children")
p.save()
print(qa_pdf.audit(p.name, HERE / "output")[0][:20])
