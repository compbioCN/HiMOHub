from himofig import *
import scipy.stats as st
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from pathlib import Path
from qa_pdf import audit

D = Path(__file__).resolve().parent


def load(f):
    return pd.read_table(D / (f + ".tsv"), dtype={"dx": str, "diagnosis_code": str})


p = Page("F11", 240)
p.dir = D / "F11"


def key(a, colors, labels, x=0.5, y=1.025, ncol=2, sz=5):
    hs = [
        Line2D([], [], marker="o", color=c, linestyle="none", markersize=sz, label=s)
        for c, s in zip(colors, labels)
    ]
    a.legend(
        handles=hs,
        loc="lower center",
        bbox_to_anchor=(x, y),
        ncol=ncol,
        borderaxespad=0,
        pad=0,
        handlelength=0.7,
        columnspacing=0.85,
    ) if False else a.legend(
        handles=hs,
        loc="lower center",
        bbox_to_anchor=(x, y),
        ncol=ncol,
        borderaxespad=0,
        borderpad=0,
        handlelength=0.7,
        columnspacing=0.85,
    )


def xline(a):
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.axvline(0, c="#8699AC", lw=0.65, zorder=-1)


def qstr(n):
    return "<0.001" if n < 0.001 else "%.3f" % n


labs = {
    17: "SLE",
    10: "CD ileum",
    45: "COPD lung",
    70: "Stable IPF",
    11: "RA I",
    36: "RA II",
    5: "Sepsis",
    56: "PD blood",
    6: "PD gingiva",
    59: "SjD",
    19: "CD ileal LP",
    66: "SSc",
    259: "MASLD",
    4: "JDM",
    54: "Pediatric SLE",
    60: "RA III",
}
s = (
    load("balance_source")
    .query("minimum >= 5 and pair=='T.09/T.13'")
    .sort_values("delta", ascending=False)
)
assert len(s) == 16 and set(labs) == set(s.id)
y = np.arange(16)
colors = np.where(s.tissue.isin(["blood", "PBMC", "white blood cells"]), BLUE, RED)
a = p.panel("A", (0, 0, 83, 95), "Treg / MAIT-like cell ratio", (28, 13, 5, 13))
xline(a)
for j in range(0, 16, 2):
    a.axhspan(j - 0.47, j + 0.47, color="#F1F5FA", lw=0, zorder=-3)
a.hlines(y, s.lo, s.hi, lw=1.25, color=colors)
a.scatter(s.delta, y, s=19, facecolors=colors, edgecolors="white", lw=0.25, zorder=4)
a.set_yticks(y, s.id.map(labs))
a.set_ylim(15.56, -0.55)
a.set_xlim(-4.8, 7.4)
a.set_xticks([-4, -2, 0, 2, 4, 6])
a.set_xlabel("Log2 ratio shift (95% CI)")
key(a, [BLUE, RED], ["Blood", "Local"], 0.29)
a.text(1, 1.02, "q = 0.017", ha="right", va="bottom", transform=a.transAxes)
a = p.panel("B", (83, 0, 46, 95), "T cell fractions", (4, 13, 5, 13))
xline(a)
for j in range(0, 16, 2):
    a.axhspan(j - 0.47, j + 0.47, color="#F1F5FA", lw=0, zorder=-3)
r = load("matched_denominators").pivot(index="cid", columns="cluster", values="relative").loc[s.cid]
a.hlines(y, r["T.09"], r["T.13"], color="#7F92A1", lw=0.9)
for k, c in [("T.09", PURPLE), ("T.13", TEAL)]:
    a.scatter(r[k], y, s=21, c=c, lw=0.3, ec="white", zorder=3)
a.set_ylim(15.56, -0.55)
a.set_xlim(-5.2, 11.8)
a.set_xticks([-4, 0, 4, 8])
a.set_yticks([])
a.set_xlabel("Percentage points")
key(a, [PURPLE, TEAL], ["Treg", "MAIT-like"])
a = p.panel("C", (129, 0, 54, 95), "91 T cell ratios", (12, 13, 4, 13))
m = load("balance").query("scope=='at_least_5'").sort_values("q_mean")
a.axvline(0, color="#91A4B5", lw=0.65)
a.axhline(-np.log10(0.05), color="#91A4B5", lw=0.65, ls="--")
a.scatter(
    m.avg,
    -np.log10(m.q_mean),
    s=20,
    ec="white",
    lw=0.35,
    c=np.where(m.q_mean.lt(0.05), RED, "#9CBED4"),
)
a.set_xlabel("Mean log2 shift")
a.set_ylabel("−log10 q")
a.set_xlim(-2.9, 2.55)
a.set_ylim(-0.08, 2.03)
a.set_xticks([-2, 0, 2])
a.set_yticks([0, 0.5, 1, 1.5, 2])
for j, xy, label in [
    (0, (-2.75, 1.79), "Treg /\nMAIT-like"),
    (1, (-2.75, 1.51), "FGFBP2+ /\nMAIT-like"),
]:
    pt = m.iloc[j]
    a.annotate(
        label,
        (pt.avg, -np.log10(pt.q_mean)),
        xytext=xy,
        va="center",
        ha="left",
        arrowprops=dict(arrowstyle="-", color="k", lw=0.6),
        linespacing=1,
    )
a = p.panel("D", (0, 95, 94, 76), "Blood and local transcript contrasts", (24, 15, 12, 10))
k = load("paired_diagnosis")
k = k.pivot(index="dx", columns="test", values=["Blood", "Local"])
k = k.reindex(k.sort_values(("Local", "Difference"), ascending=False).index)
disease = {
    "01.01": "RA",
    "01.04": "SjD",
    "01.05": "SSc",
    "01.12": "AAV",
    "02.01": "CD",
    "02.02": "UC",
    "03.01": "Asthma",
    "03.02": "COPD",
    "03.05": "Rhinitis",
    "04.01": "MS",
    "06.01": "Psoriasis",
    "06.02": "AD",
    "06.06": "HS",
    "07.01": "IgAN",
    "08.01": "PD",
    "09.01": "Sepsis",
}
z = k.loc[:, [(u, c) for u in ("Blood", "Local") for c in ("Treg", "MAIT", "Difference")]]
im = a.pcolormesh(
    z.values,
    cmap=LinearSegmentedColormap.from_list("z", [BLUE, "#95C6D8", "white", "#F5C190", RED]),
    vmin=-1.2,
    vmax=1.2,
    lw=0.45,
    edgecolors="white",
)
a.set_yticks(np.arange(len(z)) + 0.5, z.index.map(disease))
a.set_ylim(len(z), 0)
a.set_xticks(np.arange(6) + 0.5, ["Treg", "MAIT", "Diff."] * 2)
a.tick_params(length=0)
for h in a.spines.values():
    h.set_visible(False)
a.axvline(3, c="white", lw=3)
for j, u, c in [(0.25, "Blood", BLUE), (0.75, "Local", RED)]:
    a.text(j, 1.07, u, ha="center", va="bottom", weight="bold", transform=a.transAxes)
    a.plot([j - 0.247, j + 0.247], [1.025] * 2, transform=a.transAxes, clip_on=False, color=c, lw=2)
bar = p.sub((84.5, 123, 2.1, 29))
cb = p.fig.colorbar(im, cax=bar, ticks=[-1, 0, 1])
cb.outline.set_visible(False)
cb.ax.tick_params(length=0, pad=1)
bar.set_title("SD", size=9, pad=4)
a = p.panel("E", (94, 95, 89, 76), "Bulk expression across 178 sources", (24, 16, 16, 13))
xline(a)
b = load("projection_summary")
r = load("projection_source")
rng = np.random.default_rng(45)
for i, k in enumerate(["Treg", "MAIT", "Difference"]):
    for j, (site, c) in enumerate([("Blood", BLUE), ("Local", RED)]):
        y = i * 3 + j
        v = r.loc[(r.test == k) & (r.arm == site), "delta"]
        a.scatter(v, y + rng.uniform(-0.30, 0.30, len(v)), s=7, alpha=0.31, c=c, lw=0)
        t = b[(b.test == k) & (b.arm == site)].iloc[0]
        a.hlines(y, t.lo, t.hi, color="black", lw=1.5)
        a.scatter([t.avg], [y], marker="D", zorder=4, ec="black", lw=0.5, c="white", s=17)
        a.text(1.045, y, qstr(t.q_mean), ha="left", va="center", transform=a.get_yaxis_transform())
a.set_xlim(-2.15, 2.15)
a.set_xticks([-2, -1, 0, 1, 2])
a.set_ylim(7.8, -0.8)
a.set_yticks([0.5, 3.5, 6.5], ["Treg", "MAIT-like", "Difference"])
a.set_xlabel("Case − control (SD)")
key(a, [BLUE, RED], ["Blood (81)", "Local (97)"], 0.38, 0.98)
a.text(1.12, 1.02, "q", va="bottom", ha="center", transform=a.transAxes)
a = p.panel("F", (0, 171, 65, 69), "Inflamed sites at follow-up", (24, 16, 5, 13))
tx = load("tx_pairs_private")
counts = pd.crosstab(tx.site, tx.status)[
    ["Inflamed to Non_Inflamed", "Inflamed to Inflamed"]
].reindex(["Terminal_Ileum", "Ascending_Colon", "Descending_Colon", "Sigmoid", "Rectum"])
assert counts.sum().sum() == 53
for j, (k, c) in enumerate(zip(counts.columns, [TEAL, RED])):
    left = 0 if j == 0 else counts.iloc[:, 0]
    bars = a.barh(np.arange(5), counts[k], height=0.65, left=left, color=c)
    for patch, n in zip(bars, counts[k]):
        if n:
            a.text(
                patch.get_x() + patch.get_width() / 2,
                patch.get_y() + patch.get_height() / 2,
                str(n),
                ha="center",
                va="center",
            )
a.set_yticks(np.arange(5), ["Ileum", "Ascending", "Descending", "Sigmoid", "Rectum"])
a.set_ylim(4.66, -0.66)
a.set_xlabel("Biopsy pairs")
a.spines["left"].set_visible(False)
a.tick_params(axis="y", length=0)
key(a, [TEAL, RED], ["Resolved", "Persistent"], 0.27, 0.97)
q = load("resolution")
x = load("resolution_private")
for i, (field, title, sl, txt) in enumerate(
    [
        ("balance", "Treg / MAIT-like ratio", "Log2 ratio change", "q = 0.020"),
        ("rTreg", "Regulatory T cells", "Change (percentage points)", "q < 0.001"),
    ]
):
    a = p.panel("GH"[i], (65 + 59 * i, 171, 59, 69), title, (14, 16, 6, 13))
    X = np.column_stack(
        [np.ones(len(x)), x.fraction, x.diagnosis_code.eq("02.02"), x[field + "_pre"]]
    )
    v = x[field].values
    bet = np.linalg.lstsq(X, v, rcond=None)[0]
    assert np.isclose(bet[1], q[q.metric.eq(field)].iloc[0].delta)
    val = v - (X[:, 2:] - X[:, 2:].mean(0)) @ bet[2:]
    xx = np.linspace(0, 1, 51)
    yy = bet[0] + bet[1] * xx + X[:, 2:].mean(0) @ bet[2:]
    a.axhline(0, color="#8FA2B2", lw=0.6, ls="--")
    a.plot(xx * 100, yy, c="black", lw=1.05, zorder=2)
    for code, c in [("02.01", PURPLE), ("02.02", GOLD)]:
        pick = x.diagnosis_code.eq(code)
        n = pick.sum()
        dx = rng.normal(0, 0.018, n)
        a.scatter(
            100 * (x.fraction[pick] + dx),
            val[pick],
            color=c,
            s=20,
            alpha=0.9,
            ec="black",
            lw=0.28,
            zorder=3,
        )
    a.set_xticks([0, 50, 100])
    a.set_xlim(-10, 110)
    a.set_xlabel("Sites resolved (%)")
    a.set_ylabel(sl)
    key(a, [PURPLE, GOLD], ["CD", "UC"], 0.16, 0.99)
    a.text(1.10, 1.03, txt, transform=a.transAxes, ha="right", va="bottom")
p.save()
issues, docs, imgs = audit("F11", D)
pd.DataFrame(issues).to_csv("QA_F11.tsv", sep="\t", header=False, index=False)
print(issues[:22])
pd.DataFrame(docs).to_csv("F11_fonts.tsv", sep="\t", header=False, index=False)
