from himofig import *
from gut import frames, Q, U
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from phenotype.plots import forest
import qa_pdf


def data(k):
    return pd.read_table(U / ("Bowel_" + k + ".tsv"), dtype={"path": str})


def labels(x, y, text, **kw):
    p.fig.text(x / p.w, 1 - y / p.h, text, va="center", **kw)


def legend(x, y, c, text):
    p.fig.add_artist(
        Rectangle(
            (x / p.w, 1 - (y + 1.25) / p.h),
            2.5 / p.w,
            2.5 / p.h,
            fc=c,
            ec="none",
            transform=p.fig.transFigure,
        )
    )
    labels(x + 3.5, y, text)


p = Page("S53", 244)
a = p.panel("A", (0, 0, 66, 59), "Crohn disease, 152 sites", (4, 15, 4, 8))
t = (
    pd.read_pickle(Q / "measurements.pkl")[0]
    .pivot(index=["who", "site"], columns="week", values="active")
    .dropna()
    .astype(int)
)
tot = t.groupby([0, 6, 22]).size().to_dict()
assert sum(tot.values()) == 152
a.axis("off")
a.set(xlim=(-0.13, 2.13), ylim=(-4, 173))
legend(5, 10, BLUE, "Uninvolved")
legend(31, 10, RED, "Involved")
ranges = {}
for j in range(3):
    y = 0
    for ss in [0, 1]:
        y0 = y
        for path, n in sorted(tot.items(), key=lambda item: (item[0][j], item[0])):
            if path[j] != ss:
                continue
            ranges[path, j] = y
            y += n
        c = [BLUE, RED][ss]
        a.add_patch(Rectangle((j - 0.044, y0), 0.088, y - y0, color=c, zorder=5))
        a.text(
            j + 0.06 if j == 0 else j - 0.06,
            (y + y0) / 2,
            str(y - y0),
            ha="left" if j == 0 else "right",
            va="center",
            weight="bold",
            zorder=7,
        )
        y += 16
    a.text(j, -8, ["Baseline", "Week 6", "Week 22"][j], va="top", ha="center")
for path, n in tot.items():
    for j in range(2):
        u = np.linspace(0, 1, 80)
        f = u * u * (3 - 2 * u)
        y = ranges[path, j] * (1 - f) + ranges[path, j + 1] * f
        a.fill_between(
            j + u, y, y + n, facecolor=[BLUE, RED][path[0]], lw=0.28, edgecolor="white", alpha=0.4
        )
b = p.panel("B", (66, 0, 64, 59), "Paired segments", (20, 18, 4, 11))
tr = data("tracking").query("scope=='All'")
colors = [BLUE, TEAL, PURPLE, RED]
groups = ["Clear", "Resolved", "New", "Persistent"]
for j, (x, k) in enumerate([(70, "Clear"), (92, "Resolved"), (70, "New"), (92, "Persistent")]):
    legend(x, 10 if j < 2 else 14, colors[j], k)
for j, w in enumerate(["6", "22", "Post"]):
    z = tr[tr.visit == w].set_index("course").loc[groups]
    n = z.segments.sum()
    v = 0.0
    for k, co in zip(groups, colors):
        s = z.loc[k, "segments"]
        b.barh(j, 100 * s / n, left=v, color=co, height=0.7)
        v += 100 * s / n
b.set(
    xlim=(0, 100),
    ylim=(2.52, -0.52),
    yticks=[0, 1, 2],
    yticklabels=["W6", "W22", "Anti-TNF"],
    xticks=[0, 50, 100],
    xlabel="Sites (%)",
)
b.tick_params(axis="y", length=0)
b.spines["left"].set_visible(False)
c = p.panel("C", (130, 0, 53, 59), "Later involvement", (12, 11, 3, 13))
for i, (r, n) in enumerate([(3, 63), (9, 24)]):
    c.bar(i, 100 * r / n, width=0.6, color=colors[i])
    c.text(i, 100 * r / n + 1, f"{r}/{n}", ha="center", va="bottom", weight="bold")
c.set(
    xlim=(-0.62, 1.62),
    xticks=[0, 1],
    xticklabels=["Clear", "Resolved"],
    ylabel="Week 22 (%)",
    yticks=[0, 15, 30, 45],
    ylim=(0, 50),
    xlabel="Week 6 history",
)
a = p.panel("D", (0, 59, 87, 82), "RNA change by site history", (27, 17, 3, 10))
v = data("change").query('scope=="All"')
cols = ["Clear", "Resolved", "Persistent"]
times = ["6", "22", "Post"]
vlbl = ["W6", "W22", "Post"]
names = [
    "Epithelial injury",
    "Transport",
    "Colonic",
    "Myeloid",
    "IFN",
    "ISG",
    "Early",
    "Matrix",
    "Homing",
    "Ig",
    "Plasma",
    "Cytotoxic",
    "Effector",
    "T markers",
    "Retention",
]
mat = np.array(
    [
        v[(v.course == g) & (v.visit == w)].set_index("program").loc[names, ["beta", "q"]].values
        for g in cols
        for w in times
    ]
)
im = a.imshow(
    mat[:, :, 0].T,
    cmap=LinearSegmentedColormap.from_list("q", [BLUE, "#fbfcfa", RED]),
    vmin=-1.1,
    vmax=1.1,
    aspect="auto",
)
i, j = np.where(mat[:, :, 1] < 0.05)
a.scatter(i, j, c="black", s=10)
for x in [2.5, 5.5]:
    a.axvline(x, color="white", lw=2)
for j, tit in enumerate(cols):
    labels(36.5 + j * 19, 68, tit, ha="center", weight="bold")
a.set_xticks(range(9), ["6", "22", "TNF"] * 3)
a.xaxis.tick_top()
a.set_yticks(range(len(names)), names)
a.tick_params(length=0)
a.spines[:].set_visible(False)
p.fig.colorbar(
    im, cax=p.sub((44, 133.5, 31, 2)), orientation="horizontal", ticks=[-1, 0, 1]
).ax.tick_params(length=1, pad=0.8)
labels(26, 135, "SD")
vv = data("residual").query('time=="Follow" and course=="Resolved"')
co = [BLUE, TEAL, PURPLE]
for i, (k, lab) in enumerate(
    [
        ("Epithelial injury", "Injury RNA"),
        ("Transport", "Transport RNA"),
        ("Cytotoxic", "Cytotoxic RNA"),
        ("Retention", "Residency RNA"),
    ]
):
    a = p.panel("EFGH"[i], (88 + i % 2 * 47.5, 59 + 41 * (i // 2), 47.5, 41), lab, (11, 9, 4, 12))
    forest(a, vv[vv.program == k], vlbl, co, "Gap (SD)", lims=(-1.55, 1.78))
    a.set_xticks([-1, 0, 1])

for i, (acc, w, d) in enumerate(frames()):
    a = p.panel(
        "IJK"[i],
        (i * 61, 142, 61, 55),
        ["CD, week 6", "CD, week 22", "CD and UC, anti-TNF"][i],
        (12, 9, 4, 13),
    )
    sel = ["Epithelial injury", "Cytotoxic"]
    h = d[d.group == "Resolved"].groupby("who")
    delta = h[sel].mean() - h[[m + "_base" for m in sel]].mean().set_axis(sel, axis=1)
    r = (
        data("divergence")
        .query(
            'visit==@w and course=="Resolved" and scope=="All" and contrast=="Cytotoxic vs Epithelial injury"'
        )
        .iloc[0]
    )
    assert np.isclose((delta.Cytotoxic - delta.iloc[:, 0]).mean(), r.beta)
    for z0 in delta.values:
        a.plot([0, 1], z0, lw=0.67, color="#96b9c7", alpha=0.8)
    a.plot([0, 1], delta.mean(), color="k", lw=1.4)
    for j, c in enumerate([RED, PURPLE]):
        a.scatter(np.full(len(delta), j), delta.iloc[:, j], s=10, color=c)
        a.scatter(j, delta.iloc[:, j].mean(), s=32, marker="D", color="black", zorder=3)
    print(w, delta.values.min(), delta.values.max())
    a.text(
        0.5,
        0.985,
        "n = %d    q = %.3f" % (len(delta), r.q),
        ha="center",
        va="top",
        transform=a.transAxes,
    )
    a.set(
        xlim=(-0.38, 1.44),
        ylim=(-4.42, 3.32),
        xticks=[0, 1],
        xticklabels=["Injury", "Cytotoxic"],
        ylabel="Change (SD)",
        yticks=[-4, -2, 0, 2],
    )
    a.axhline(0, lw=0.7, ls=":", c="k")
cv = data("course")
for i, (k, lab) in enumerate(
    [
        ("Epithelial injury", "Epithelial injury"),
        ("Cytotoxic", "Cytotoxicity"),
        ("Transport", "Transport"),
    ]
):
    a = p.panel("LMN"[i], (i * 61, 195, 61, 49), lab, (12, 12, 4, 12))
    for track, c in zip(["000", "100", "101", "111"], [BLUE, TEAL, GOLD, RED]):
        z = cv[(cv.path == track) & (cv.program == k)]
        a.errorbar(z.week, z["mean"], yerr=z.se, fmt="o-", color=c, lw=1.25, ms=4, capsize=1.8)
    a.set(
        xlim=(-2, 24),
        xticks=[0, 6, 22],
        xlabel="Week",
        ylim=(-1.25, 1.65),
        yticks=[-1, 0, 1],
        ylabel="RNA (SD)",
    )
for x, lab, c in zip(
    [3, 33, 77, 139],
    ["Always clear", "Cleared", "Reinvolved", "Persistent"],
    [BLUE, TEAL, GOLD, RED],
):
    legend(x, 204, c, lab)
p.save()
print(qa_pdf.audit("S53", HERE / "output")[0][:5])
