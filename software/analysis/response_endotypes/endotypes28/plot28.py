from himofig import Page, PAL, PURPLE, TEAL, GOLD, BLUE, RED, plt, LINE, mpl
from tree import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle, Polygon
from scipy.cluster.hierarchy import dendrogram
from matplotlib.lines import Line2D

cmap = LinearSegmentedColormap.from_list("association", [BLUE, PAL[15], "#FFFFFF", "#F7B6A5", RED])
f, br, rho, bc, L, M = pd.read_pickle(Q / "tree.pkl")
order = leaves_list(L)
labels = [names[f[i]] for i in order]
lst = [
    "S100 and complement",
    "CA2 and PLVAP",
    "ITLN2 and PDPN",
    "Cytotoxic and CD1",
    "Early stress",
]
abbr = ["S100 + complement", "CA2 + PLVAP", "ITLN2 + PDPN", "Cytotoxic + CD1", "Early stress"]
colors = [PURPLE, TEAL, GOLD, BLUE, RED]


def read(k):
    return pd.read_table(P / ("Gradient28_" + k + ".tsv"))


def txt(p, x, y, v, **kw):
    o = dict(ha="left", va="center", size=9, color="black")
    o.update(kw)
    return p.fig.text(x / p.w, 1 - y / p.h, v, **o)


def block(p, x, y, w, h, c):
    p.fig.add_artist(
        Rectangle(
            (x / p.w, 1 - (y + h) / p.h), w / p.w, h / p.h, transform=p.fig.transFigure, fc=c, lw=0
        )
    )


def grid(a, n, m):
    for z in range(n + 1):
        a.axhline(z - 0.5, c="white", lw=0.65)
    for z in range(m + 1):
        a.axvline(z - 0.5, c="white", lw=0.65)


def off(a):
    for sp in a.spines.values():
        sp.set_visible(False)
    a.tick_params(left=False, bottom=False)


def qlabel(v):
    if v < 0.001:
        return "<0.001"
    return ("%.3f" % v) if v < 1 else "1"


def bar(p, x, y, w, h, v=0.75):
    a = p.sub((x, y, w, h))
    a.pcolormesh(
        np.linspace(-v, v, 257),
        np.arange(2),
        np.linspace(-v, v, 256)[None, :],
        cmap=cmap,
        vmin=-v,
        vmax=v,
        edgecolors="face",
        lw=0.05,
    )
    off(a)
    a.set_yticks([])
    a.set_xticks([-v, 0, v], [str(-v).replace("-", "−"), "0", str(v)])


def tile(a, arr, lim):
    n, m = arr.shape
    a.pcolormesh(
        np.arange(m + 1) - 0.5,
        np.arange(n + 1) - 0.5,
        arr,
        cmap=cmap,
        edgecolors="face",
        lw=0.1,
        vmin=-lim,
        vmax=lim,
    )
    a.set_ylim(n - 0.5, -0.5)
    a.set_xlim(-0.5, m - 0.5)


def s84():
    p = Page("S84", 236)
    # order along both axes matches the program labels at left
    a = p.panel("A", (0, 0, 183, 155), "Expression program hierarchy", pad=(37, 24, 25, 10))
    atext = p.sub((0, 0, 183, 155))
    atext.axis("off")
    x = read("pairs").query('split=="Donors"')
    H = pd.DataFrame(M, index=[names[i] for i in f], columns=[names[i] for i in f]).loc[
        labels, labels
    ]
    K = pd.DataFrame(np.nan, index=labels, columns=labels)
    for r in x.itertuples():
        K.loc[r.left, r.right] = K.loc[r.right, r.left] = r.rho
    y = H.to_numpy().copy()
    t = np.tril_indices(len(y), -1)
    y[t] = K.to_numpy()[t]
    np.fill_diagonal(y, np.nan)
    tile(a, y, 0.75)
    off(a)
    a.set_xticks([])
    a.set_yticks(range(len(order)), labels)
    a.tick_params(axis="y", pad=8)
    d = p.sub((37, 10, 121, 11))
    dendrogram(
        L, no_labels=True, ax=d, above_threshold_color="black", link_color_func=lambda k: "black"
    )
    for ll in d.collections:
        ll.set_linewidth(0.65)
    d.axhline(0.8, c=RED, lw=0.8, ls="--")
    d.axis("off")
    dx = 121 / len(order)
    for i, k in enumerate(lst):
        inds = np.where(np.isin(order, br[k]))[0]
        b = inds.min()
        w = len(inds)
        assert b + w - 1 == inds.max()
        block(p, 37 + b * dx, 21.5, w * dx, 1.8, colors[i])
        block(p, 34.5, 24 + b * dx, 1.8, w * dx, colors[i])
        a.add_patch(
            Rectangle((b - 0.5, b - 0.5), w, w, fill=False, ec="black", lw=0.65, clip_on=False)
        )
        for j in inds:
            a.add_patch(Rectangle((j - 0.5, j - 0.5), 1, 1, fc=colors[i], lw=0))
    a.plot([-0.5, 30.5], [-0.5, 30.5], c="white", lw=0.6)
    # study counts in upper and lower triangular legend
    for i, (x0, caption) in enumerate(
        [(85, "Learning, 14 diseases"), (132, "Donors, 11 diseases")]
    ):
        u = p.sub((x0, 1, 5, 5))
        u.axis("off")
        u.add_patch(
            Polygon([(0, 1), (1, 1), (1, 0)] if i == 0 else [(0, 1), (0, 0), (1, 0)], fc="black")
        )
        txt(p, x0 + 6, 3.6, caption)
    txt(p, 171, 39, "Mean ρ", ha="center", weight="bold")
    u = p.sub((162, 45, 4, 42))
    off(u)
    u.pcolormesh(
        np.arange(2),
        np.linspace(-0.75, 0.75, 257),
        np.linspace(-0.75, 0.75, 256)[:, None],
        cmap=cmap,
        vmin=-0.75,
        vmax=0.75,
        edgecolors="face",
        lw=0.05,
    )
    u.set_xticks([])
    u.set_yticks([-0.75, 0, 0.75], ["−0.75", "0", "0.75"])
    u.yaxis.tick_right()
    u.tick_params(right=False)
    # disease-level correlation matrix
    med = (
        read("diagnoses")
        .query('split=="Donors"')
        .pivot(index="branch", columns="diagnosis", values="rho")
        .loc[lst]
    )
    dxs = med.loc["Early stress"].sort_values(ascending=False).index
    med = med[dxs]
    b = p.panel("B", (0, 155, 95, 81), "Co-expression in held-out donors", pad=(37, 13, 2, 34))
    tile(b, med.values, 0.75)
    b.set_yticks(range(5), abbr)
    b.tick_params(axis="y", pad=8)
    dxlab = {
        "Rheumatoid arthritis": "RA",
        "Ulcerative colitis": "UC",
        "Crohn disease": "Crohn",
        "Lupus nephritis": "Nephritis",
    }
    b.set_xticks(
        range(11),
        [dxlab.get(r, r) for r in med.columns],
        rotation=69,
        ha="right",
        rotation_mode="anchor",
    )
    for idx, j in enumerate(lst):
        block(p, 34.5, 168 + idx * 6.8 + 0.4, 1.8, 6, colors[idx])
    grid(b, 5, 11)
    off(b)
    for i, j in zip(*np.where(med.isna())):
        b.text(j, i, "×", ha="center", va="center", size=11)
    for j in range(2):
        c = p.panel(
            "CD"[j],
            (95 + j * 44, 155, 44, 81),
            ["Bulk tissue", "Cross-lineage"][j],
            pad=(2, 13, 14, 34),
        )
        if j == 0:
            tab = (
                read("summary")
                .query('split=="Donors" and metric=="delta"')
                .set_index("branch")
                .loc[lst]
            )
        else:
            tab = (
                read("cell_summary")
                .query('split=="Held out" and mode=="Between" and measure=="difference"')
                .set_index("branch")
                .loc[lst]
                .rename(columns={"rho": "effect"})
            )
        c.axvline(0, c="black", ls=":", lw=0.8)
        qpos = [0.445, 0.245][j]
        for i, row in enumerate(tab.itertuples()):
            c.plot([row.lo, row.hi], [i, i], c="black", lw=0.85)
            c.scatter(row.effect, i, fc=colors[i], ec="black", lw=0.45, s=24, zorder=4)
            c.text(qpos, i, qlabel(row.q), va="center")
        c.text(qpos, -0.96, "q", weight="bold", va="center")
        c.set_yticks([])
        c.set_xlim([(-0.065, 0.427), (-0.115, 0.228)][j])
        c.set_xticks([[0, 0.2, 0.4], [-0.1, 0, 0.1, 0.2]][j])
        c.set_xlabel("Within − outside\nbranch (Δρ)")
        c.set_ylim(4.5, -0.5)
        c.spines["left"].set_visible(False)
    p.save()


def s85():
    p = Page("S85", 236)
    a = p.panel("A", (0, 0, 98, 80), "Held-out programs in ten diseases", pad=(33, 16, 5, 13))
    tab = (
        read("projection")
        .query('split=="Donors"')
        .pivot(index="diagnosis", columns="model", values="value")
        .sort_values("Continuous", ascending=False)
    )
    typ = [("6 groups", PURPLE, "s"), ("First PC", TEAL, "^"), ("Continuous", RED, "o")]
    for i, (_, r) in enumerate(tab.iterrows()):
        a.plot(
            [min(r[t] for t, _, _ in typ), max(r[t] for t, _, _ in typ)], [i] * 2, c="black", lw=0.7
        )
    for j, (key, col, mk) in enumerate(typ):
        a.scatter(
            tab[key],
            np.arange(len(tab)),
            marker=mk,
            edgecolor="black",
            lw=0.35,
            c=col,
            s=21,
            zorder=4,
        )
        pos = (0.09, 0.395, 0.665)[j]
        a.plot(
            pos,
            1.08,
            marker=mk,
            mec="black",
            mew=0.35,
            c=col,
            ms=4.6,
            clip_on=False,
            transform=a.transAxes,
        )
        a.text(
            pos + 0.05, 1.08, ["6 groups", "PC1", "5 axes"][j], va="center", transform=a.transAxes
        )
    a.set_ylim(len(tab) - 0.5, -0.5)
    a.set_xlim(0, 0.37)
    a.set_xticks([0, 0.1, 0.2, 0.3])
    a.set_yticks(range(len(tab)), tab.index)
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)
    a.set_xlabel("Program reconstruction R²")
    b = p.panel("B", (98, 0, 85, 80), "Five axes vs simpler models", pad=(21, 15, 16, 12))
    t = (
        read("comparison")
        .query('split=="Donors"')
        .set_index("model")
        .loc[["First PC", "Same branch"] + [str(i) + " groups" for i in range(2, 7)]]
    )
    b.axvline(0, c="black", ls=":", lw=0.7)
    for i, u in enumerate(t.itertuples()):
        b.plot([u.lo, u.hi], [i] * 2, c="black", lw=0.9)
        b.scatter(u.gain, i, c=PURPLE if i > 1 else TEAL, s=28, ec="black", lw=0.4, zorder=2)
        b.text(0.2, i, qlabel(u.q), va="center")
    b.text(0.2, -0.85, "q", va="center", weight="bold")
    b.set_yticks(range(len(t)), ["PC1", "Own axis"] + t.index.tolist()[2:])
    b.set_ylim(len(t) - 0.5, -0.5)
    b.spines["left"].set_visible(False)
    b.tick_params(axis="y", length=0)
    b.set_xlabel("Gain in reconstruction R²")
    b.set_xlim(-0.005, 0.191)
    b.set_xticks([0, 0.05, 0.1, 0.15])
    c = p.panel("C", (0, 80, 98, 96), "Clinical associations", pad=(37, 19, 4, 24))
    clinical = read("clinical")
    ref = [
        "Ileal SES-CD",
        "CRP",
        "Inflamed biopsy",
        "Mayo",
        "Low FEV1",
        "SLEDAI",
        "CDAI",
        "Healing at week 8",
        "Response at week 6",
        "Response at week 8",
        "ACR response at day 15",
    ]
    ours = clinical.pivot(index="endpoint", columns="branch", values="rho").loc[ref, lst].values
    sig = clinical.pivot(index="endpoint", columns="branch", values="q").loc[ref, lst].values
    tile(c, ours, 0.6)
    off(c)
    grid(c, *ours.shape)
    c.set_xticks(
        range(5),
        [
            "S100 +\ncomplement",
            "CA2 +\nPLVAP",
            "ITLN2 +\nPDPN",
            "Cytotoxic\n+ CD1",
            "Early\nstress",
        ],
        rotation=45,
        ha="right",
        rotation_mode="anchor",
    )
    for i in range(5):
        block(p, 37 + 11.4 * i, 152, 10.9, 1.4, colors[i])
    c.set_yticks(
        range(len(ref)),
        [
            "CD, SES-CD",
            "CD, CRP",
            "UC, site activity",
            "UC, Mayo",
            "COPD, low FEV1",
            "SLE, SLEDAI",
            "RA, CDAI",
            "UC, healing wk 8",
            "UC, response wk 6",
            "CD, response wk 8",
            "sJIA, ACR day 15",
        ],
    )
    c.axhline(6.5, color="black", lw=0.8)
    for i, j in zip(*np.where(sig < 0.05)):
        c.scatter(j, i, c="black", s=9)
    txt(p, 9, 90.5, "Spearman ρ")
    bar(p, 31, 89, 24, 3, 0.6)
    txt(p, 65, 91, "●  q < 0.05")
    d = p.panel("D", (98, 80, 85, 96), "Early stress and bowel outcomes", pad=(18, 22, 16, 23))
    inter = read("interactions").query('branch=="Early stress"')
    tasks = ["GEO/GSE112366", "GEO/GSE206285", "GEO/GSE92415"]
    d.set_xscale("log")
    d.axvline(1, c="black", ls=":", lw=0.8)
    for j, (key, lab, col) in enumerate(
        [
            ("active", "Active", RED),
            ("placebo", "Placebo", BLUE),
            ("interaction", "Interaction", PURPLE),
        ]
    ):
        offy = j * 0.28 - 0.28
        t = inter[inter.term == key].set_index("project").loc[tasks]
        for i, v in enumerate(t.itertuples()):
            d.plot([v.lo, v.hi], [i + offy] * 2, c=col, lw=1)
            d.scatter(v.odds_ratio, i + offy, fc=col, ec="black", lw=0.4, s=24, zorder=4)
            d.text(5.55, i + offy, qlabel(v.q), va="center")
        pos = (0.01, 0.43, 0.92)[j]
        d.plot(
            pos - 0.15,
            1.19,
            marker="o",
            mec="black",
            mew=0.35,
            c=col,
            ms=4.7,
            clip_on=False,
            transform=d.transAxes,
        )
        d.text(pos - 0.09, 1.19, lab, va="center", transform=d.transAxes)
    d.text(5.55, -0.64, "q", weight="bold", va="center")
    d.set_ylim(2.50, -0.49)
    d.set_xlim(0.11, 4.9)
    d.set_yticks(range(3), ["CD\nwk 8", "UC\nwk 8", "UC\nwk 6"])
    d.set_xticks([0.125, 0.25, 0.5, 1, 2, 4], ["0.125", "0.25", "0.5", "1", "2", "4"])
    d.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    d.tick_params(axis="y", length=0)
    d.spines["left"].set_visible(False)
    d.set_xlabel("Odds ratio per s.d.")
    endpoints = pd.read_pickle(Q / "endpoints.pkl")
    rng = np.random.default_rng(134)
    for j, (k, tit, key, branch, yl, col) in enumerate(
        [
            (112366, "Crohn disease", "ses_cd", "S100 and complement", "Ileal SES-CD", PURPLE),
            (121239, "Systemic lupus", "sledai", "Cytotoxic and CD1", "SLEDAI", BLUE),
            (
                80060,
                "Juvenile arthritis",
                "acr response at day 15",
                "Early stress",
                "Day 15 ACR response",
                RED,
            ),
        ]
    ):
        e = p.panel("EFG"[j], (j * 61, 176, 61, 60), tit, pad=(13, 15, 3, 12))
        project = f"GEO/GSE{k}"
        u = endpoints[project, key]
        stat = clinical.loc[
            (clinical.project == project)
            & (clinical.branch == branch)
            & (clinical.kind == ("Treatment" if j == 2 else "Activity"))
        ].iloc[0]
        jitter = 0.1 if j < 2 else 1.45
        e.scatter(
            u[branch],
            u.endpoint + rng.uniform(-jitter, jitter, len(u)),
            s=14,
            fc=col,
            alpha=0.8,
            ec="black",
            lw=0.35,
        )
        e.set_xlabel(abbr[lst.index(branch)] + " (z)")
        e.set_ylabel(yl)
        txt(
            p,
            j * 61 + 6.5,
            186.4,
            "ρ = %.2f,  q %s" % (stat.rho, "< 0.001" if stat.q < 0.001 else "= %.3f" % stat.q),
        )
        e.margins(0.08, 0.08)
    p.save()


if __name__ == "__main__":
    s84()
    s85()
