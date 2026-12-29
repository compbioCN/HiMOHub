from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from scipy import stats
from analysis14 import book, X, P, G, arms, CH, fn, name, U

cmap = LinearSegmentedColormap.from_list(
    "ink", ["#316696", "#72abc9", "#f8f7fa", "#e99883", "#b33d3c"]
)
t = lambda k: pd.read_table(k + ".tsv", dtype={"dx": str})
short = {name(g): s for g, s in book.short.items()}
short[fn] = "CHI3L2 response"
qval = lambda q: "<0.001" if q < 0.001 else f"{q:.3f}"


def tx(x, y, v, **kw):
    p.fig.text(x / p.w, 1 - y / p.h, v, ha="center", va="center", **kw)


def bar(x, y, w, c, limits, lab):
    b = p.sub((x, y, w, 2))
    b.imshow(np.arange(100)[None], aspect="auto", cmap=c, interpolation="bilinear")
    b.axis("off")
    tx(x + w / 2, y - 2, lab)
    tx(x - 4.9, y + 1, limits[0])
    tx(x + w + 4.3, y + 1, limits[1])


def clear(a):
    a.tick_params(length=0)
    [s.set_visible(False) for s in a.spines.values()]


def panel_A():
    a = p.panel("A", (0, 0, 74, 123), "Skin minus blood", (34, 17, 17, 1))
    x = t("replication")
    y = x[x.week == 12].sort_values("q")
    z = x[x.week == 1].set_index("feature").loc[y.feature]
    M = np.column_stack([z.effect_A, z.effect_U, y.effect_A, y.effect_U])
    a.imshow(M, cmap=cmap, vmin=-17, vmax=17, aspect="auto", interpolation="nearest")
    for i in range(27):
        a.axhline(i - 0.5, c="white", lw=0.55)
    a.axvline(1.5, c="white", lw=1.8)
    a.set_yticks(range(len(M)), [short[k] for k in y.feature])
    a.set_xticks(range(4), ["A", "U", "A", "U"])
    a.xaxis.tick_top()
    clear(a)
    for j, lab in enumerate(a.get_yticklabels()):
        if y.iloc[j].q < 0.05:
            lab.set_weight("bold")
        a.text(3.85, j, qval(y.iloc[j].q), va="center")
    tx(39.8, 9.8, "W1", weight="bold")
    tx(51.2, 9.8, "W12", weight="bold")
    tx(65, 14.3, "q (12)", weight="bold")
    bar(48, 4, 17, cmap, ["−17", "17"], "Δ rank")


def panel_B():
    a = p.panel("B", (74, 0, 55, 61), "Adalimumab", (13, 14, 2, 11))
    b = p.panel("C", (129, 0, 54, 61), "Ustekinumab", (12, 14, 2, 11))
    for d, ax in zip(arms, [a, b]):
        for loc, col, off in [("skin", RED, -0.05), ("blood", BLUE, 0.05)]:
            z = np.array([G[d, loc, w][CH] for w in [0, 1, 12]])
            lo = stats.t.ppf(0.975, z.shape[1] - 1) * stats.sem(z, axis=1)
            ax.errorbar(
                np.arange(3) + off,
                z.mean(1),
                yerr=lo,
                c=col,
                marker="o",
                ms=4,
                capsize=2,
                lw=1.5,
                label=loc.title(),
            )
        ax.set(
            xlim=(-0.25, 2.25),
            ylim=(18, 105),
            xticks=[0, 1, 2],
            xticklabels=["0", "1", "12"],
            yticks=[20, 40, 60, 80, 100],
            xlabel="Week",
            ylabel="CHI3L2 rank",
        )
        ax.legend(
            loc="lower center",
            ncol=2,
            bbox_to_anchor=(0.5, 1.02),
            columnspacing=0.6,
            handletextpad=0.25,
            handlelength=1.15,
        )
        v = t("member_change")
        q = v[
            (v.week == 12) & (v.feature == CH) & (v.drug == d) & (v.tissue == "skin minus blood")
        ].q.item()
        ax.text(
            0.5,
            0.1,
            "q " + ("< 0.001" if q < 0.001 else "= %.4f" % q),
            transform=ax.transAxes,
            ha="center",
            va="center",
        )


def panel_D():
    a = p.panel("D", (74, 62, 65, 61), "PASI improvement", (29, 15, 6, 1))
    genes = [fn] + [z for z in book.loc["PF036"].genes.split("|") if z in U["PF036"]]
    c = pd.concat([t("clinical_members"), t("clinical")])
    c = c[c.week == 12]
    z = pd.concat([t("extension_members"), t("extension_programs")])
    L = [c[c.tissue == loc].set_index("feature").reindex(genes) for loc in ["skin", "blood"]] + [
        z.set_index("feature").reindex(genes)
    ]
    v = np.column_stack([g.r for g in L])
    q = np.column_stack([g.q for g in L])
    a.imshow(v, cmap=cmap, vmin=-0.55, vmax=0.55, aspect="auto", interpolation="nearest")
    for i in range(len(genes)):
        for j in range(3):
            if not np.isfinite(v[i, j]):
                a.text(j, i, "–", va="center", ha="center")
            if q[i, j] < 0.05:
                a.scatter(j, i, c="black", s=14, ec="white", lw=0.55)
    a.set_yticks(range(len(genes)), ["Program"] + genes[1:])
    a.set_xticks([0, 1, 2], ["Skin", "Blood", "Ext."])
    a.xaxis.tick_top()
    a.axhline(0.5, c="white", lw=1.4)
    clear(a)
    bar(113, 68, 13, cmap, ["−0.55", "0.55"], "ρ")
    b = p.panel("E", (139, 62, 44, 61), "PASI75", (13, 14, 2, 10))
    d = t("external_dots")
    rnd = np.random.default_rng(30)
    for v, col in [(0, BLUE), (1, RED)]:
        x = d[d.response == v].CHI3L2
        b.scatter(
            v + rnd.uniform(-0.28, 0.28, len(x)), x, s=11, ec="white", lw=0.2, c=col, alpha=0.75
        )
        b.plot([v - 0.27, v + 0.27], [x.median()] * 2, c="black", lw=1.6)
    b.set(
        xticks=[0, 1],
        xticklabels=["No", "Yes"],
        ylabel="Δ CHI3L2",
        yticks=[-80, -40, 0],
        xlim=(-0.55, 1.55),
    )
    b.text(0.5, 1.055, "q = 0.030", ha="center", transform=b.transAxes)


def panel_F():
    d = t("discovery_dots")
    for i, (loc, lab) in enumerate([("skin", "Skin"), ("blood", "Blood")]):
        a = p.panel("FG"[i], (i * 59, 124, 59, 60), lab + " at week 12", (15, 14, 2, 11))
        for dr, c in zip(arms, [PURPLE, TEAL]):
            q = d[(d.tissue == loc) & (d.drug == dr)]
            a.scatter(q.PASI_improvement, q.CHI3L2, c=c, s=13, alpha=0.8, ec="white", lw=0.3)
        a.axhline(0, c="black", lw=0.5, ls=":", zorder=0)
        a.set(
            xlim=(-25, 107),
            ylim=(-92, 42),
            xticks=[0, 50, 100],
            yticks=[-80, -40, 0, 40],
            xlabel="PASI improvement (%)",
            ylabel="Δ CHI3L2",
        )
        x = t("clinical_members")
        v = x[(x.feature == CH) & (x.tissue == loc) & (x.week == 12)].iloc[0]
        a.text(
            0.5,
            1.07,
            f"ρ = {v.r:.2f}   q = {v.q:.3f}".replace("-", "−"),
            ha="center",
            transform=a.transAxes,
        )
    a = p.panel("H", (118, 124, 65, 60), "Treatment vs placebo", (26, 12, 12, 12))
    r = t("controlled_changes")
    r = r[r.feature == CH].set_index("model").loc[["A1073", "A1109", "A16", "A258"]]
    a.axvline(0, c="black", lw=0.5, ls=":")
    a.set(
        xlim=(-80, 50),
        ylim=(3.5, -0.5),
        yticks=range(4),
        yticklabels=["Secukinumab", "Tofacitinib", "Golimumab", "Ustekinumab"],
        xticks=[-60, 0, 40],
        xlabel="Δ CHI3L2 contrast",
    )
    for i, v in enumerate(r.itertuples()):
        col = RED if i < 2 else BLUE
        a.plot([v.lo, v.hi], [i, i], c=col)
        a.scatter(v.effect, i, s=13, c=col)
        a.text(1.2, i, qval(v.q), transform=a.get_yaxis_transform(), ha="center", va="center")
    a.text(1.2, 1.04, "q", transform=a.transAxes, ha="center")


def panel_I():
    a = p.panel("I", (0, 185, 87, 62), "Programs linked to CHI3L2", (33, 10, 15, 11))
    s = t("cochange_summary").head(9)
    a.axvline(0, c="black", lw=0.55, ls=":")
    a.set(
        ylim=(len(s) - 0.5, -0.5),
        yticks=range(len(s)),
        yticklabels=[short[v] for v in s.feature],
        xlim=(-0.02, 0.84),
        xticks=[0, 0.4, 0.8],
        xlabel="Pooled correlation",
    )
    for i, v in enumerate(s.itertuples()):
        col = RED if v.feature == "Hyaluronan turnover" else BLUE
        a.plot([v.lo, v.hi], [i, i], c=col)
        a.scatter(v.rho, i, c=col, s=15)
        a.text(1.15, i, qval(v.q), transform=a.get_yaxis_transform(), ha="center", va="center")
    a.text(1.15, 1.03, "q", transform=a.transAxes, ha="center")
    b = p.panel("J", (87, 185, 96, 62), "Perivascular matrix and CHI3L2", (35, 11, 4, 11))
    r = t("cochanges")
    r = (
        r[r.feature == "Perivascular matrix organization"]
        .set_index("model")
        .loc[["A20", "A21", "A1049", "A1050", "A1051", "A1073", "A1109", "B124", "A16", "A258"]]
    )
    b.axvline(0, c="black", lw=0.5)
    b.axhline(7.5, c="black", lw=0.55, ls=":")
    b.set(
        xlim=(-0.89, 0.76),
        ylim=(9.5, -0.5),
        xticks=[-0.8, -0.4, 0, 0.4],
        xlabel="Within-arm correlation",
        yticks=range(10),
        yticklabels=[
            "Adalimumab",
            "Ustekinumab",
            "Etanercept",
            "Ustekinumab 90",
            "Ustekinumab 45",
            "Secukinumab",
            "Tofacitinib",
            "Ixekizumab",
            "Golimumab",
            "Ustekinumab",
        ],
    )
    for i, row in enumerate(r.itertuples()):
        col = RED if i < 8 else BLUE
        lo, hi = np.tanh(np.arctanh(row.r) + np.array([-1, 1]) * 1.96 / np.sqrt(row.n - 3))
        b.plot([lo, hi], [i, i], c=col, lw=0.95)
        b.scatter(row.r, i, c=col, s=12)
    b.text(0.5, 1.05, "P = 0.003   q = 0.077", ha="center", transform=b.transAxes)
    b.text(0.79, 0.53, "Skin", transform=b.transAxes)
    b.text(0.065, 0.06, "Gut", transform=b.transAxes)


p = Page("S17", 247)
panel_A()
panel_B()
panel_D()
panel_F()
panel_I()
p.save()
