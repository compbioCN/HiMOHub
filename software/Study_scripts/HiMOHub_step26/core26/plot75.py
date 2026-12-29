"""Held-out intestinal projection and transfer across three epithelial contrasts."""

from art import *
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

p = Page("S75", 246)
ID = "Inflammatory decline"
MS = "Matrix shift"
order = [
    ID,
    MS,
    "Keratin decline",
    "Barrier change",
    "Gland",
    "Injury",
    "Enterocyte",
    "Myeloid stress",
]
lab = ["Decline", "Matrix", "Keratin", "Barrier", "Gland", "Injury", "Enterocyte", "Myeloid"]
organs = ["Gut", "Skin", "Airway"]
col = {"Gut": RED, "Skin": PURPLE, "Airway": TEAL}
cases = ["IBD II", "IBD IN", "IBD NN", "PsO day 3", "PsO day 14", "PsO week 28"]
clabel = ["IBD II", "IBD IN", "IBD NN", "PsO d3", "PsO d14", "PsO w28"]
cmap = LinearSegmentedColormap.from_list("bwr", [BLUE, "#90C3DB", "white", "#F5AF9A", "#D84634"])


def txt(x, y, s, **kwargs):
    return p.fig.text(x / p.width, 1 - y / p.height, s, ha="center", va="center", **kwargs)


def line(a):
    a.axvline(0, c="black", ls=":", lw=0.65, zorder=1)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


def bar(a, im, rect, lim, name):
    b = p.sub(rect)
    ticks = [-lim, 0, lim] if im.norm.vmin < 0 else [0, lim / 2, lim]
    c = p.fig.colorbar(im, cax=b, orientation="horizontal", ticks=ticks)
    c.outline.set_visible(False)
    c.ax.tick_params(pad=1, length=0)
    b.text(-0.16, 0.5, name, transform=b.transAxes, ha="right", va="center")


def paint(a, mat, q, labels, cap, positive=False):
    assert np.isfinite(mat).all()
    cm = (
        LinearSegmentedColormap.from_list(
            "contribution", ["white", "#9CCBCF", "#377A9C", "#2E3875"]
        )
        if positive
        else cmap
    )
    im = a.imshow(
        mat, cmap=cm, interpolation="nearest", aspect="auto", vmin=0 if positive else -cap, vmax=cap
    )
    if q is not None:
        j, i = np.where(q < 0.05)
        a.scatter(i, j, c="k", s=7, lw=0)
    a.tick_params(length=0)
    a.set_xticks([])
    a.set_yticks(range(len(labels)), labels)
    a.spines[:].set_visible(False)
    return im


def dot(a, x, i, c, diamond=False):
    a.hlines(i, x.lo, x.hi, lw=1.15, color=c)
    a.plot(
        x.beta,
        i,
        marker="D" if diamond else "o",
        ms=3.9,
        lw=0,
        mec=c,
        mfc=c if x.q < 0.05 else "white",
    )


def quality(a, x, i):
    a.text(
        1.035,
        i,
        "<0.001" if x.q < 0.001 else f"{x.q:.3f}",
        ha="left",
        va="center",
        transform=a.get_yaxis_transform(),
    )


def key(a, items, h=1.02, columns=2):
    a.legend(
        handles=[
            Line2D([0], [0], marker=s, ms=4, mfc=c, mec=c, lw=0, label=v) for s, c, v in items
        ],
        ncol=columns,
        loc="lower center",
        bbox_to_anchor=(0.43, h),
        borderaxespad=0,
        columnspacing=0.75,
        handletextpad=0.25,
        handlelength=0.65,
    )


def nancy():
    x = pd.read_pickle(Q / "bowel.pkl").query('study=="GSE282122"').copy()
    x["donor"] = x.pid.str.replace("GSE282122_", "")
    linkage = pd.read_pickle(HERE / "core24/private/link.pkl")[1][["donor", "site", "Nancy"]]
    v = x.merge(linkage, on=["donor", "site"], validate="1:1")
    assert len(v) == 88 and v.groupby("pid").Nancy.nunique().max() == 1
    r = v.groupby("pid")[["Nancy", ID, "change " + MS]].mean().dropna()
    assert len(r) == 33 and set(r.Nancy) == set(range(5))
    scores = data("gut_patient")
    for j, (marker, mode, field, color, title, ylab) in enumerate(
        [
            (ID, "Index", ID, BLUE, "Inflammatory decline", "Follow-up score"),
            (MS, "Change", "change " + MS, RED, "Matrix shift", "Score change"),
        ]
    ):
        a = p.panel("AB"[j], (j * 51, 0, 51, 56), title, (13, 13, 3, 13))
        q = scores[
            (scores.measure == marker) & (scores.readout == "Nancy") & (scores.exposure == mode)
        ].iloc[0]
        rho = -r.Nancy.rank().corr(r[field].rank())
        np.testing.assert_allclose(q.beta, rho, atol=1e-8)
        a.axhline(0, c="#94A7BA", lw=0.7, ls=":")
        for score, h in r.groupby("Nancy"):
            vals = np.sort(h[field])
            m = np.median(vals)
            # Small deterministic offsets within each tied pathology class keep all points visible.
            jitter = np.zeros(len(vals))
            for t in range(len(vals)):
                near = np.flatnonzero(abs(vals[:t] - vals[t]) < 0.23)
                jitter[t] = next(
                    s
                    for s in [0, -0.15, 0.15, -0.30, 0.30, -0.41, 0.41]
                    if all(abs(jitter[u] - s) > 0.075 for u in near)
                )
            a.scatter(-score + jitter, vals, s=15, c=color, lw=0.35, ec="white", zorder=4)
            a.plot([-score - 0.36, -score + 0.36], [m, m], c="k", lw=1.2, zorder=2)
        a.set(
            xlabel="−Nancy at follow-up",
            ylabel=ylab,
            xlim=(-4.53, 0.53),
            xticks=range(-4, 1),
            ylim=((-3, 4) if j == 0 else (-4, 2.5)),
            yticks=([-2, 0, 2, 4] if j == 0 else [-4, -2, 0, 2]),
        )
        note(a, f"ρ = {rho:.2f}, " + qlab(q.q), y=1.04)
    a = p.panel("C", (102, 0, 81, 56), "Patient-level associations", (19, 12, 3, 14))
    u = scores.copy()
    u["column"] = u.readout + " " + u.exposure
    cols = [m + " " + s for m in ["Nancy", "Hist", "Endo", "R"] for s in ["Index", "Change"]]
    grid = lambda y: u.pivot(index="measure", columns="column", values=y).loc[order, cols].values
    im = paint(a, grid("beta"), grid("q"), lab, 0.6)
    for j, v in enumerate(["−Nancy", "Hist.", "Endo.", "Rem."]):
        a.text((j + 0.5) / 4, 1.04, v, ha="center", transform=a.transAxes)
        if j:
            a.axvline(2 * j - 0.5, color="white", lw=1.3)
    a.set_xticks(range(8), ["Post", "Δ"] * 4)
    bar(a, im, (139, 48, 25, 2), 0.6, "ρ")


def compare():
    a = p.panel("D", (0, 57, 68, 61), "224 active segments at entry", (20, 14, 3, 13))
    z = data("gut_resolution").query('study=="All"')
    line(a)
    for j, (mode, c) in enumerate([("Change", BLUE), ("Baseline adjusted", RED)]):
        u = z[z.model == mode].set_index("axis").loc[order]
        for i, x in enumerate(u.itertuples()):
            dot(a, x, i + (j - 0.5) * 0.38, c, j)
    a.set(
        ylim=(7.57, -0.55),
        xlim=(-1.4, 1.8),
        xlabel="Resolved − persistent",
        yticks=range(8),
        yticklabels=lab,
        xticks=[-1, 0, 1],
    )
    key(a, [("o", BLUE, "Change"), ("D", RED, "Adjusted")])
    a = p.panel("E", (68, 57, 69, 61), "Transfer of 100-gene scores", (25, 11, 13, 13))
    line(a)
    z = data("cross_transfer").query("family=='Transfer'").set_index(["origin", "target"])
    keys = [
        ("Gut", "Skin"),
        ("Skin", "Gut"),
        ("Skin", "Airway"),
        ("Airway", "Skin"),
        ("Gut", "Airway"),
        ("Airway", "Gut"),
    ]
    for i, k in enumerate(keys):
        x = z.loc[k]
        dot(a, x, i, col[k[0]])
        quality(a, x, i)
    a.set(
        yticks=range(6),
        yticklabels=[k + " → " + l for k, l in keys],
        ylim=(5.57, -0.55),
        xlim=(-0.4, 0.4),
        xticks=[-0.3, 0, 0.3],
        xlabel="Target contrast",
    )
    a.text(1.14, 1.02, "q", transform=a.transAxes, weight="bold")
    a = p.panel("F", (137, 57, 46, 61), "Shared gene sets", (16, 10, 2, 18))
    z = data("cross_panels").query('family=="Panel"')
    rows = ["Gland", "Defense", "Basal", "Reactive", "Type 2"]
    grid = lambda k: z.pivot(index="marker", columns="tissue", values=k).loc[rows, organs].values
    im = paint(a, grid("beta"), grid("q"), rows, 0.75)
    a.set_xticks(range(3), organs, rotation=40, ha="right", rotation_mode="anchor")
    bar(a, im, (153, 111, 23, 2), 0.75, "Effect")


def models():
    z = data("cross_adjusted")
    for j, (tissue, marker, other, third) in enumerate(
        [("Gut", "Gland", "Skin score", "+ injury"), ("Skin", "Defense", "Gut score", "+ keratins")]
    ):
        a = p.panel(
            "GH"[j],
            (j * 60, 119, 60, 57),
            "Inactive intestinal sites" if tissue == "Gut" else "Lesional skin vs reference",
            (18, 15, 4, 12),
        )
        g = z[z.tissue == tissue]
        line(a)
        scat = [
            ("transfer", col["Skin" if tissue == "Gut" else "Gut"], other),
            (marker, col[tissue], marker),
        ]
        for l, (term, c, lab0) in enumerate(scat):
            for i, x in enumerate(g[g.marker == term].itertuples()):
                dot(a, x, i + (l - 0.5) * 0.33, c, l)
        key(a, [("o", scat[0][1], other), ("D", scat[1][1], marker)], 1.05)
        a.set(
            yticks=range(3),
            yticklabels=["Base", "Both axes", third],
            ylim=(2.5, -0.5),
            xlabel="Estimated contrast",
        )
        if j == 0:
            a.set(xlim=(-0.1, 0.66), xticks=[0, 0.2, 0.4, 0.6])
        else:
            a.set(xlim=(-0.15, 1.08), xticks=[0, 0.5, 1])
    a = p.panel("I", (120, 119, 63, 57), "Defense − reactive keratins", (14, 11, 14, 12))
    d = data("cross_panels").query("marker=='Defense minus Reactive'").set_index("tissue")
    line(a)
    for i, h in enumerate(organs):
        v = d.loc[h]
        dot(a, v, i, col[h])
        quality(a, v, i)
    a.set(
        yticks=range(3),
        yticklabels=organs,
        xlim=(-1.2, 1),
        xticks=[-1, 0, 1],
        xlabel="Panel difference",
        ylim=(2.5, -0.5),
    )
    a.text(1.14, 1.02, "q", weight="bold", transform=a.transAxes)


def sources():
    a = p.panel("J", (0, 177, 57, 69), "Skin site gaps (n = 27)", (14, 19, 4, 13))
    z = data("cross_long")
    a.axhline(0, c="k", lw=0.55, ls=":")
    terms = [
        ("Intestinal signature", RED, "Gut score"),
        ("Epidermal defense", PURPLE, "Defense"),
        ("Reactive keratins", TEAL, "Keratins"),
    ]
    for i, (measure, c, t) in enumerate(terms):
        y = z[z.measure == measure].set_index("visit").loc[["Baseline", "Follow-up", "Week 52"]]
        xx = np.arange(3) + 0.12 * (i - 1)
        a.errorbar(xx, y.beta, [y.beta - y.lo, y.hi - y.beta], fmt="-", lw=1, c=c, capsize=1.5)
        for u, x in zip(xx, y.itertuples()):
            a.plot(u, x.beta, "o", ms=4, mfc=c if x.q < 0.05 else "white", mec=c)
    key(a, [("o", c, l) for _, c, l in terms], 1.01)
    a.set(
        xlabel="Week",
        xticks=range(3),
        xticklabels=["0", "12", "52"],
        ylabel="Lesion − reference",
        ylim=(-0.45, 1.65),
        xlim=(-0.4, 2.4),
        yticks=[0, 0.5, 1, 1.5],
    )
    a = p.panel("K", (57, 177, 60, 69), "Defense RNA by lineage", (17, 19, 3, 21))
    z = data("cross_origins").query("visit=='Follow-up'")
    b = (
        z[z.measure == "Defense"]
        .pivot(index="cohort", columns="lineage", values="share")
        .loc[cases]
    )
    np.testing.assert_allclose(b.sum(1), 100, atol=0.01)
    x = np.zeros(len(cases))
    handles = []
    for k, label, color in [
        ("Epithelial", "Epithelial", LINE["Epithelial"]),
        ("MonoMac", "Mono/Mac", LINE["MonoMac"]),
        ("Others", "Remaining", PAL[1]),
    ]:
        v = b[k].values if k in b else 100 - x
        a.barh(np.arange(len(cases)), v, left=x, color=color, height=0.72)
        handles.append(Patch(facecolor=color, label=label))
        x = x + v
    a.set(
        yticks=range(len(cases)),
        yticklabels=clabel,
        ylim=(5.5, -0.5),
        xlim=(0, 100),
        xticks=[0, 50, 100],
        xlabel="RNA share (%)",
    )
    a.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.36, 1.02),
        ncol=2,
        columnspacing=0.7,
        handlelength=0.85,
        handletextpad=0.28,
    )
    a.tick_params(axis="y", length=0)
    a.spines.left.set_visible(False)
    a = p.panel("L", (117, 177, 66, 69), "Cell sources by transcript", (16, 19, 2, 21))
    z = z.copy()
    z["k"] = z.lineage + " " + z.measure
    gs = ["S100A8", "S100A9", "LCN2", "PI3"]
    ks = [j + " " + k for j in ["Epithelial", "MonoMac"] for k in gs]
    arr = z.pivot(index="cohort", columns="k", values="share").loc[cases, ks].values
    im = paint(a, arr, None, clabel, 100, True)
    a.axhline(2.5, c="white", lw=1.5)
    a.axvline(3.5, c="white", lw=1.5)
    a.set_xticks(range(8), gs * 2, rotation=60, ha="right", rotation_mode="anchor")
    for j, name in enumerate(["Epithelial", "Mono/Mac"]):
        a.text(0.25 + 0.5 * j, 1.07, name, ha="center", transform=a.transAxes)
    bar(a, im, (150, 239, 24, 1.9), 100, "Share (%)")


if __name__ == "__main__":
    nancy()
    compare()
    models()
    sources()
    p.save()
    issues, docs, images = qa_pdf.audit("S75", p.dir.parent)
    print(docs[0])
    print(issues[:24])
    assert not issues
