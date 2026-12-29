from himofig import *
from matplotlib.patches import Rectangle
from qa_pdf import audit

W = Path(__file__).resolve().parent
src = W / "public"
data = W / "data"
output = W.parent / "output"
assert not (output / "S40").is_symlink()


def read(k):
    return pd.read_table(src / f"{k}.tsv")


p = Page("S40", height=227)
c = read("cohorts")
d = pd.read_pickle(data / "score.pkl")
h = pd.read_pickle(data / "followup.pkl")
gaps = pd.read_pickle(data / "gaps.pkl")


def axis(a):
    a.axvline(0, c="k", lw=0.7, ls=":", zorder=0)


def dot(a, y, r, color, marker="o", scale=1):
    a.errorbar(
        r.beta * scale,
        y,
        xerr=(r.hi - r.lo) * scale * 0.5,
        c=color,
        fmt=marker,
        capsize=1.9,
        lw=1.05,
        ms=4,
    )


def point(a, x, y, txt, col):
    a.scatter(x, y, transform=a.transAxes, c=col, s=18, lw=0, clip_on=False)
    a.text(x + 0.048, y, txt, transform=a.transAxes, va="center", clip_on=False)


for i, label in enumerate(["CD", "COPD"]):
    u = d[label]
    r = c.iloc[i]
    a = p.panel(
        "AB"[i], (58 * i, 0, 58, 54), ["CD gut (n = 67)", "COPD sputum (n = 19)"][i], (12, 9, 3, 12)
    )
    xl = [(-3.3, 2.65), (-2.25, 2.25)][i]
    yl = [(-2.35, 3.8), (-2.35, 2.7)][i]
    x0 = u.b_Local.median()
    y0 = 0.5 * (u[u.local_high].Local.min() + u[~u.local_high].Local.max())
    a.add_patch(Rectangle((xl[0], y0), x0 - xl[0], yl[1] - y0, fc="#FBE5DF", ec="none"))
    a.axvline(x0, ls=":", lw=0.75, color="k")
    a.axhline(y0, ls=":", lw=0.75, color="k")
    a.scatter(
        u.b_Local,
        u.Local,
        c=np.where(u.discordant, RED, BLUE),
        s=17,
        alpha=0.87,
        lw=0.3,
        ec="white",
    )
    a.set(
        xlim=xl,
        ylim=yl,
        xlabel="Blood score",
        ylabel="Local score",
        xticks=[-2, 0, 2],
        yticks=[-2, 0, 2],
    )
    a.text(0.05, 0.966, f"{int(u.discordant.sum())} of {len(u)}", transform=a.transAxes, va="top")
    a.text(0.98, 0.966, f"r = {r.paired_r:.2f}", transform=a.transAxes, va="top", ha="right")
from statsmodels.stats.proportion import proportion_confint

a = p.panel("C", (116, 0, 67, 54), "Local high, blood low", (32, 9, 2, 12))
for j, row in c.iterrows():
    n = row.local_high_blood_low
    N = row.n
    l0, h0 = proportion_confint(n, N, method="wilson")
    a.plot([100 * l0, 100 * h0], [8 - j] * 2, color=RED, lw=1.1)
    a.scatter(100 * n / N, 8 - j, s=17, lw=0.4, edgecolor="white", color=RED, zorder=3)
    a.text(100, 8 - j, f"{n}/{N}", ha="right", va="center")
a.set(
    yticks=np.arange(9)[::-1],
    yticklabels=[
        "CD gut",
        "COPD sputum",
        "COPD airway",
        "COPD BAL",
        "Asthma airway",
        "Asthma nose",
        "RA joint fluid",
        "GPP skin",
        "PsA joint",
    ],
    xticks=[0, 25, 50, 75],
    xlabel="Donors (%)",
    ylim=(-0.57, 8.57),
    xlim=(0, 101),
)
a.tick_params(axis="y", length=0)
pair = read("pair_slopes").query('model=="Primary"')
pooled = read("pooled").query('model=="Primary"')
for i, (key, label, xlim, ticks) in enumerate(
    [
        ("S100", "S100", (-0.33, 1.34), [0, 0.5, 1]),
        ("Early", "Early response", (-0.63, 1.77), [-0.5, 0, 0.5, 1, 1.5]),
        ("Tcell", "Cytotoxicity", (-1.8, 1.42), [-1, 0, 1]),
    ]
):
    a = p.panel("DEF"[i], (61 * i, 54, 61, 53), label, (14, 13, 3, 12))
    axis(a)
    for pos, name, col in [(0.01, "8/12", RED), (0.36, "9/10", BLUE), (0.7, "Δβ", "k")]:
        point(a, pos, 1.112, name, col)
    for j, s in enumerate(["CD", "COPD"]):
        for t, (term, color) in enumerate(
            [("Local8_12", RED), ("Local9_10", BLUE), ("Difference", "k")]
        ):
            u = pair.query("disease==@s and term==@term and outcome==@key").iloc[0]
            dot(a, 2 - j + 0.27 - t * 0.27, u, color)
    r = pooled.query('term=="Difference" and outcome==@key').iloc[0]
    dot(a, 0, r, PURPLE, "D")
    a.set(
        yticks=[0, 1, 2],
        yticklabels=["Pooled", "COPD", "CD"],
        ylim=(-0.68, 2.55),
        xlim=(-1.8, 1.8),
        xticks=[-1, 0, 1],
        xlabel="Standardized slope",
    )
    a.text(
        0.5,
        0.015,
        f"q = {r.q:.3f}    I² = {r.I2 * 100:.0f}%",
        va="bottom",
        ha="center",
        transform=a.transAxes,
        bbox=dict(fc="white", ec="none", pad=0.3),
    )
l = (
    pd.read_pickle(data / "cd.pkl")[0]
    .xs(0, level=1)
    .loc[gaps.index]
    .Local.groupby(level=["who", "active"])
    .mean()
    .unstack()
)
u = d["CD"].loc[l.index]
a = p.panel("G", (0, 107, 58, 59), "CD sites (n = 56)", (12, 14, 3, 12))
point(a, 0.01, 1.105, "Low blood", TEAL)
point(a, 0.64, 1.105, "Other", PURPLE)
a.plot([-3, 5], [-3, 5], c="k", ls=":", lw=0.75)
a.scatter(l[0], l[1], c=np.where(u.blood_low, TEAL, PURPLE), s=18, alpha=0.88, lw=0.3, ec="white")
a.set(
    xlim=(-2.9, 4.95),
    ylim=(-2.9, 4.95),
    xticks=[-2, 0, 2, 4],
    yticks=[-2, 0, 2, 4],
    xlabel="Uninvolved gut",
    ylabel="Inflamed gut",
)
a.text(0.98, 0.035, "52 of 56", ha="right", va="bottom", transform=a.transAxes)
a = p.panel("H", (58, 107, 68, 59), "Inflamed minus uninvolved", (23, 14, 4, 12))
axis(a)
point(a, 0.0, 1.105, "All", PURPLE)
point(a, 0.33, 1.105, "Low blood", TEAL)
within = read("within")
for j, key in enumerate(["Local", "S100", "Early", "Tcell"]):
    for sub, off, color in [("All", 0.18, PURPLE), ("Low blood", -0.18, TEAL)]:
        r = within.query("subset==@sub and outcome==@key").iloc[0]
        dot(a, 3 - j + off, r, color)
        if r.q < 0.05:
            a.text(r.hi + 0.08, 3 - j + off - 0.06, "*", size=11, va="center")
a.set(
    yticks=[3, 2, 1, 0],
    yticklabels=["Four genes", "S100", "Early", "Cytotoxic"],
    ylim=(-0.5, 3.56),
    xlabel="Adjusted difference",
    xlim=(-0.17, 3.12),
    xticks=[0, 1, 2],
)
a = p.panel("I", (126, 107, 57, 59), "Matched gut segments", (12, 14, 2, 12))
tr = read("segment_transitions")
point(a, -0.02, 1.105, "Active", RED)
point(a, 0.42, 1.105, "Inactive", TEAL)
for j, (w, ab) in enumerate([(6, 1), (6, 0), (22, 1), (22, 0)]):
    v = tr[(tr.week == w) & (tr.baseline == ab)]
    xpos = 0
    for ac, co in [(1, RED), (0, TEAL)]:
        n = int(v[v.followup == ac].segments.iloc[0])
        a.bar(j, n, bottom=xpos, color=co, alpha=0.88, width=0.78, ec="white", lw=0.55)
        a.text(
            j,
            xpos + n / 2 if n >= 10 else 6,
            str(n),
            ha="center",
            va="center",
            bbox=dict(fc="white", ec="none", pad=0.05) if n < 10 else None,
        )
        xpos += n
a.set(
    yticks=[0, 30, 60, 90],
    xticks=[0, 1, 2, 3],
    xticklabels=["+", "−", "+", "−"],
    ylim=(0, 100),
    ylabel="Segments",
)
for tx, k in [(0.27, "Wk 6"), (0.73, "Wk 22")]:
    a.text(tx, -0.195, k, ha="center", va="top", transform=a.transAxes, size=10)
follow = read("followup").query('family=="Initial active-inactive gap"')
for i, w in enumerate([6, 22]):
    t = h[w].dropna(subset=["gap_Local"])
    n = len(t)
    r = follow.query('week==@w and marker=="Local"').iloc[0]
    a = p.panel("JK"[i], (i * 59, 166, 59, 61), f"Week {w} (n = {n})", (13, 13, 3, 12))
    x = np.c_[np.ones(n), t[["active_base", "b_Local", "induction"]]]
    res = lambda y: y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
    x1 = res(t.gap_Local)
    y1 = res(t.change) * 100
    assert abs(x1.dot(y1) / x1.dot(x1) - r.beta * 100) < 1e-6
    axis(a)
    a.axhline(0, ls=":", c="k", lw=0.65)
    a.scatter(x1, y1, c=np.where(t.blood_low, TEAL, PURPLE), s=16, alpha=0.84, lw=0.3, ec="white")
    xx = np.array([min(x1), max(x1)])
    a.plot(xx, 100 * r.beta * xx, c="k", lw=1.1)
    a.set(
        xticks=[-2, 0, 2],
        yticks=[-40, 0, 40],
        xlim=(-3.4, 3.7),
        ylim=(-58, 59),
        xlabel="Initial RNA gap",
        ylabel="Δ Involved sites (pp)",
    )
    a.text(
        0.5,
        1.09,
        f"β = {100 * r.beta:.1f}   q = {r.q:.3f}",
        va="center",
        ha="center",
        transform=a.transAxes,
    )
a = p.panel("L", (118, 166, 65, 61), "Baseline RNA gaps", (22, 13, 3, 12))
axis(a)
for x, label, col in [(0.05, "Wk 6", BLUE), (0.51, "Wk 22", RED)]:
    point(a, x, 1.09, label, col)
for j, key in enumerate(["Local", "S100", "Early", "Tcell"]):
    for w, off, col in [(6, 0.18, BLUE), (22, -0.18, RED)]:
        r = follow.query("week==@w and marker==@key").iloc[0]
        dot(a, 3 - j + off, r, col, scale=100)
        if r.q < 0.05:
            a.text(r.hi * 100 + 0.6, 3 - j + off - 0.06, "*", ha="left", va="center", size=11)
a.set(
    yticks=[3, 2, 1, 0],
    yticklabels=["Four genes", "S100", "Early", "Cytotoxic"],
    ylim=(-0.52, 3.55),
    xlabel="Slope (pp per unit)",
    xlim=(-4, 16.7),
    xticks=[0, 5, 10, 15],
)
p.save()
issues, docs, images = audit("S40", output)
pd.DataFrame(
    docs,
    columns=["figure", "characters", "fonts", "smallest", "largest", "images", "dpi", "margin"],
).to_csv(W / "fonts.tsv", sep="\t", index=False)
pd.DataFrame(issues, columns=["figure", "level", "check", "details"]).to_csv(
    W / "qa.tsv", sep="\t", index=False
)
print(issues[:9])
