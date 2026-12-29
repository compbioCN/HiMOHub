from himofig import *
import qa_pdf
from matplotlib.lines import Line2D
from scipy import stats
from visits import S15, H

sys.path.insert(0, str(S15 / "output/S23"))
from sources import cohorts

plot = Page("F3", 245)
pan = plot.panel


def read(name):
    return pd.read_table(H / (name + ".tsv"), keep_default_na=False)


def prev(name):
    return pd.read_table(S15 / "differential" / (name + ".tsv"), keep_default_na=False)


def xy(a, x, y, s, **kwargs):
    a.text(
        x,
        y,
        s,
        ha=kwargs.pop("ha", "center"),
        va=kwargs.pop("va", "center"),
        transform=a.transAxes,
        **kwargs,
    )


def legend(a, cc, ll, x=0.5, y=1.04):
    hs = [
        Line2D([], [], marker="o", color=c, linestyle="none", markersize=5, label=s)
        for c, s in zip(cc, ll)
    ]
    a.legend(
        handles=hs,
        loc="lower center",
        bbox_to_anchor=(x, y),
        ncol=2,
        borderaxespad=0,
        borderpad=0,
        handlelength=0.65,
        columnspacing=0.8,
    )


def frame(a, ticks, labels, lims, xlabel, xt):
    a.axvline(0, lw=0.7, c="#92A3BD", zorder=-1)
    a.set_yticks(ticks, labels)
    a.tick_params(axis="y", length=0)
    a.spines.left.set_visible(False)
    a.set_xlim(lims)
    a.set_xlabel(xlabel)
    a.set_xticks(xt)


def interval(a, y, m, l, h, c):
    a.errorbar(
        m,
        y,
        xerr=[[m - l], [h - m]],
        fmt="o",
        lw=1.1,
        capsize=1.6,
        mew=0.85,
        color=c,
        ms=4,
        zorder=3,
    )


def obs(a, x, y, c):
    a.plot(x, y, "o", color=c, ms=4.2, mec="white", mew=0.3)


def fmt(v):
    return "<0.001" if v < 0.001 else f"{v:.3f}"


def colq(a, y, q, x=1.05):
    a.text(x, y, fmt(q), ha="left", va="center", transform=a.get_yaxis_transform())


def qc(a, x=1.05):
    a.text(x, 1.05, "q", ha="left", va="bottom", transform=a.transAxes, weight="bold")


a = pan("A", (0, 0, 56, 80), "91 T cell ratios", (13, 10, 4, 13))
m = prev("balance").query("scope=='at_least_5'").sort_values("q_mean")
a.axvline(0, color="#91A4B5", lw=0.65)
a.axhline(-np.log10(0.05), color="#91A4B5", lw=0.65, ls="--")
a.scatter(
    m.avg,
    -np.log10(m.q_mean),
    s=21,
    ec="white",
    lw=0.4,
    c=np.where(m.q_mean.lt(0.05), RED, "#8CB4D2"),
)
a.set_xlabel("Mean log2 shift")
a.set_ylabel("−log10 q")
a.set_xlim(-2.9, 2.6)
a.set_ylim(-0.08, 2.11)
a.set_xticks([-2, 0, 2])
a.set_yticks([0, 0.5, 1, 1.5, 2])
for j, loc, label in [
    (0, (-2.77, 1.88), "Treg / MAIT-like"),
    (1, (-2.77, 1.56), "FGFBP2+ / MAIT-like"),
]:
    pt = m.iloc[j]
    a.annotate(
        label,
        (pt.avg, -np.log10(pt.q_mean)),
        xytext=loc,
        va="center",
        ha="left",
        arrowprops=dict(arrowstyle="-", color="k", lw=0.6),
    )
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
    prev("balance_source")
    .query("minimum>=5 and pair=='T.09/T.13'")
    .sort_values("delta", ascending=False)
)
assert len(s) == 16
a = pan("B", (56, 0, 78, 80), "Treg / MAIT-like cell ratio", (24, 13, 4, 13))
b = pan("C", (134, 0, 49, 80), "T cell fractions", (3, 13, 5, 13))
Y = np.arange(16)
for ax in [a, b]:
    for j in range(0, 16, 2):
        ax.axhspan(j - 0.46, j + 0.46, color="#F1F5FA", lw=0, zorder=-3)
    ax.set_ylim(15.56, -0.55)
frame(a, Y, s.id.map(labs), (-4.8, 7.4), "Log2 ratio shift", [-4, -2, 0, 2, 4, 6])
colors = np.where(s.tissue.isin(["blood", "PBMC", "white blood cells"]), BLUE, RED)
a.hlines(Y, s.lo, s.hi, lw=1.2, color=colors)
a.scatter(s.delta, Y, s=20, facecolors=colors, ec="white", lw=0.3, zorder=3)
legend(a, [BLUE, RED], ["Blood", "Local"], 0.22)
xy(a, 1.01, 1.069, "q = 0.017", ha="right")
r = prev("matched_denominators").pivot(index="cid", columns="cluster", values="relative").loc[s.cid]
b.hlines(Y, r["T.09"], r["T.13"], color="#7F92A1", lw=0.9)
for k, c in [("T.09", PURPLE), ("T.13", TEAL)]:
    b.scatter(r[k], Y, s=21, c=c, lw=0.3, ec="white", zorder=3)
frame(b, [], [], (-5.2, 11.8), "Percentage points", [-4, 0, 4, 8])
legend(b, [PURPLE, TEAL], ["Treg", "MAIT-like"])
d = pd.read_pickle(H / "tmp_data.pkl")
ped = cohorts().query("id==54")
for i in range(2):
    a = pan("DE"[i], (i * 58, 80, 58, 56), ["Managed SLE", "Pediatric SLE"][i], (13.8, 16.4, 3, 12))
    for j, c in enumerate([RED, BLUE]):
        if i == 0:
            z = d.loc[d.state.eq(["managed", "na"][j]), ["STAT1", "balance"]]
        else:
            z = ped.loc[ped.case.eq(1 - j), ["STAT1", "Balance"]].rename(
                columns={"Balance": "balance"}
            )
        x = z.STAT1.to_numpy()
        y = z.balance.to_numpy()
        r, p = stats.pearsonr(x, y)
        a.scatter(
            x, y, s=[10, 18][i], color=c, edgecolors="white", linewidths=0.22, alpha=[0.75, 1][i]
        )
        span = np.array([x.min(), x.max()])
        a.plot(span, np.polyval(np.polyfit(x, y, 1), span), lw=1.45, color=c)
        v = 1.239 - j * 0.153
        a.plot(-0.085, v, "o", ms=4.6, color=c, clip_on=False, transform=a.transAxes)
        xy(a, -0.02, v, ("SLE" if not j else "Ctrl") + f" {len(x)}", ha="left")
        xy(a, 0.345, v, f"r {r:.3f}".replace("-", "−"), ha="left")
        q = [["0.003", "0.763"], ["0.031", "0.911"]][i][j]
        xy(a, 1.015, v, "q " + q, ha="right")
    a.set(
        xlim=(-6, 7),
        ylim=(-5.2, 10),
        xticks=[-6, -3, 0, 3, 6],
        yticks=[-4, 0, 4, 8],
        xlabel="STAT1 in other T cells",
        ylabel="Log2 cell ratio",
    )
for i, k in enumerate(["STAT1", "balance"]):
    a = pan("FG"[i], (116 + 33.5 * i, 80, 33.5, 56), ["STAT1", "Log2 ratio"][i], (6, 16.4, 3, 12))
    z = d.pivot(index="pair", columns="state", values=k)[["flare", "treated"]].dropna()
    xy(a, 0.5, 1.239, "10 pairs")
    xy(a, 0.5, 1.086, "q = " + ["0.022", "0.978"][i])
    for x, y in z.values:
        a.plot([0, 1], [x, y], "-o", ms=2.9, lw=0.8, c=PURPLE if y > x else TEAL, alpha=0.82)
    a.plot([0, 1], z.mean().values, "D-", color="black", lw=1.7, ms=4)
    a.set(
        xlim=(-0.29, 1.29),
        ylim=(-2.3, 7),
        yticks=[-2, 0, 2, 4, 6],
        xticks=[0, 1],
        xticklabels=["Flare", "Post"],
    )
a = pan("H", (0, 136, 66, 54), "Bulk RNA across 178 studies", (16, 13, 13, 13))
legend(a, [BLUE, RED], ["Blood", "Local"], 0.45)
qc(a)
v = prev("projection_summary")
frame(
    a,
    [4.5, 2.5, 0.5],
    ["Treg", "MAIT", "Diff."],
    (-0.83, 0.81),
    "Mean difference (SD)",
    [-0.6, 0, 0.6],
)
a.set_ylim(-0.48, 5.5)
for i, k in enumerate(["Treg", "MAIT", "Difference"]):
    for j, (b, c) in enumerate([("Blood", BLUE), ("Local", RED)]):
        u = v.loc[(v.arm == b) & (v.test == k)].iloc[0]
        y = 5 - i * 2 - j
        interval(a, y, u.avg, u.lo, u.hi, c)
        colq(a, y, u.q_mean)
v = read("adjusted")
for i in [0, 1]:
    a = pan(
        "IJ"[i],
        (66 + i * 58.5, 136, 58.5, 54),
        "ILLUMINATE-" + str(i + 1) + " at baseline",
        (19, 13, 4, 13),
    )
    legend(a, [PURPLE, TEAL], ["Balance", "STAT1"])
    frame(
        a,
        [3, 2, 1, 0],
        ["SLEDAI", "anti-dsDNA", "C3", "C4"],
        (-0.38, 0.39),
        "Adjusted rank slope",
        [-0.3, 0, 0.3],
    )
    a.set_ylim(-0.5, 3.5)
    for l, k in enumerate(["SLEDAI", "DNA", "C3", "C4"]):
        for j, (tag, c) in enumerate([("Balance", PURPLE), ("STAT1", TEAL)]):
            u = v.loc[
                (v.trial == "ILLUMINATE-" + str(i + 1)) & (v.feature == tag) & (v.clinical == k)
            ].iloc[0]
            y = 3 - l + 0.207 - j * 0.414
            interval(a, y, u.beta, u.lo, u.hi, c)
            if u.q < 0.05:
                a.text(
                    0.342 if u.beta >= 0 else -0.348,
                    y - 0.074,
                    "*",
                    ha="center",
                    va="center",
                    size=12,
                )
a = pan("K", (0, 190, 47, 55), "Serology", (12.7, 13, 3, 14))
legend(a, [BLUE, RED], ["Trial 1", "Trial 2"], 0.42)
v = read("joint")
a.axhline(0, color="#92A3BD", lw=0.7)
for j, c in enumerate([BLUE, RED]):
    u = v.loc[(v.trial == "ILLUMINATE-" + str(j + 1)) & (v.feature == "Balance")].sort_values(
        ["positive", "low"]
    )
    a.errorbar(
        np.arange(4) + 0.10 * (2 * j - 1),
        u["mean"],
        yerr=[u["mean"] - u.lo, u.hi - u["mean"]],
        fmt="o",
        ms=4,
        capsize=1.9,
        lw=1.1,
        c=c,
    )
a.set_xticks([0, 1, 2, 3], ["−\nN", "−\nL", "+\nN", "+\nL"])
a.set_xlim(-0.55, 3.45)
a.set_ylim(-0.52, 0.77)
xy(a, 0.5, 0.914, "q < 0.001")
a.set_ylabel("RNA balance (SD)")
a.set_yticks([-0.5, 0, 0.5])
a.tick_params(axis="x", length=0, pad=3)
xy(a, -0.02, -0.113, "DNA", ha="right")
xy(a, -0.02, -0.27, "C3/4", ha="right")
a = pan("L", (47, 190, 43, 55), "SLEDAI scores", (12, 13, 2.6, 14))
legend(a, [BLUE, RED], ["Trial 1", "Trial 2"], 0.39)
v = read("components")
frame(a, [2, 1, 0], ["Treg", "MAIT", "STAT1"], (-0.302, 0.171), "Rank slope", [-0.2, 0, 0.1])
a.set_ylim(-0.5, 2.5)
for l, k in enumerate(["Treg", "MAIT", "STAT1"]):
    for j, c in enumerate([BLUE, RED]):
        u = v.loc[
            (v.trial == "ILLUMINATE-" + str(j + 1)) & (v.feature == k) & (v.clinical == "SLEDAI")
        ].iloc[0]
        y = 2 - l + 0.18 - j * 0.36
        interval(a, y, u.beta, u.lo, u.hi, c)
        if u.q < 0.05:
            a.text(-0.269, y - 0.06, "*", size=12, ha="center", va="center")
a = pan("M", (90, 190, 44, 55), "Serial SLEDAI", (12, 13, 3, 14))
legend(a, [TEAL, BLUE], ["PBMC", "Blood"], 0.39)
v = read("activity")
frame(
    a,
    [3, 2, 1, 0],
    ["Treg", "MAIT", "Bal.", "STAT1"],
    (-0.70, 0.40),
    "SD per 4 points",
    [-0.6, 0, 0.3],
)
a.set_ylim(-0.56, 3.56)
for l, k in enumerate(["Treg", "MAIT", "Balance", "STAT1"]):
    for j, c in enumerate([TEAL, BLUE]):
        u = v.loc[(v.id == [121239, 72326][j]) & (v.key == k)].iloc[0]
        y = 3 - l + 0.207 - j * 0.414
        interval(a, y, u.beta, u.lo, u.hi, c)
        if u.q < 0.05:
            a.text(-0.655, y - 0.08, "*", size=12, ha="center", va="center")
a = pan("N", (134, 190, 49, 55), "Tabalumab", (17.5, 13, 3, 14))
legend(a, [BLUE, RED], ["Trial 1", "Trial 2"], 0.42)
v = read("trial")
frame(
    a,
    [3, 2, 1, 0],
    ["Bal. 16", "Bal. 52", "STAT1 16", "STAT1 52"],
    (-0.6, 0.52),
    "vs placebo (SD)",
    [-0.5, 0, 0.5],
)
a.set_ylim(-0.56, 3.56)
for l, (k, t) in enumerate(
    [("Balance", "week16"), ("Balance", "week52"), ("STAT1", "week16"), ("STAT1", "week52")]
):
    for j, c in enumerate([BLUE, RED]):
        u = v.loc[(v.id == [88885, 88886][j]) & (v.key == k) & (v.visit == t)].iloc[0]
        y = 3 - l + 0.207 - j * 0.414
        interval(a, y, u.beta, u.lo, u.hi, c)
plot.save()
issues, docs, ims = qa_pdf.audit("F3", plot.dir.parent)
(H / "checks.json").write_text(json.dumps(dict(issues=issues, docs=docs), indent=2))
print(issues[:9])
