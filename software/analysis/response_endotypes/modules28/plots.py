from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

D = Path(__file__).resolve().parent
O = D / "public"


def tab(n):
    return pd.read_table(O / f"Module28_{n}.tsv")


def txt(a, x, y, s, **kw):
    a.text(x, y, s, transform=a.transAxes, ha="center", va="center", **kw)


def lab(ax, s, c, m="o"):
    ax.plot([], [], marker=m, ms=5, linestyle="none", color=c, label=s)


def top(ax, tags, colors, y=1.02):
    for k, c in zip(tags, colors):
        lab(ax, k, c)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, y),
        ncol=len(tags),
        columnspacing=0.8,
        handlelength=0.9,
        handletextpad=0.25,
        borderpad=0,
    )


def heat(p, a, z, nm, lo, hi, cb, xt=None, yt=None):
    xx, yy, ww, hh = cb
    cm = LinearSegmentedColormap.from_list(
        "module", [BLUE, "#C1D9EB", "#FAF9F6", "#F4B28F", "#BD342C"]
    )
    cm.set_bad("#E0E3E7")
    mesh = a.pcolormesh(
        np.asarray(z), cmap=cm, vmin=lo, vmax=hi, linewidth=0.35, edgecolors="white"
    )
    n, m = z.shape
    a.set(
        xticks=np.arange(m) + 0.5,
        yticks=np.arange(n) + 0.5,
        yticklabels=yt or list(z.index),
        xticklabels=xt or list(z.columns),
    )
    a.invert_yaxis()
    a.tick_params(length=0, pad=2)
    plt.setp(a.get_xticklabels(), rotation=55, ha="right", va="top", rotation_mode="anchor")
    for t in a.spines.values():
        t.set_visible(False)
    b = p.sub(cb)
    bar = p.fig.colorbar(mesh, cax=b, orientation="horizontal", ticks=[lo, 0, hi])
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, pad=0.8)
    txt(b, -0.29, 0.5, nm)


def dot(a, x, l, h, y, col, sz=4.7, solid=True):
    a.plot([l, h], [y, y], color=col, lw=1.1)
    a.plot(x, y, "o", ms=sz, mec=col, mfc=col if solid else "white", mew=0.8)


def S80():
    p = Page("S80", 229)
    t = tab("screen")
    d = t[t.partition == "Discovery"].set_index("program")
    v = t[t.partition == "Validation"].set_index("program")
    sig = v[v.q < 0.05].sort_values("mean_r", ascending=False)
    tab1 = tab("study")
    tab1 = tab1[tab1.fold == "Held out"]
    source = [
        "GSE298578",
        "GSE194078",
        "GSE175453",
        "GSE296117",
        "5bd01deb-01e",
        "GSE309906",
        "GSE163314",
        "GSE307297",
        "GSE231993",
        "2b81ecc4-6ee",
        "8e47ed12-c65",
        "56bbabcb-396",
        "9bfecd44-e6b",
    ]
    st = [
        "PBMC 1",
        "PBMC 2",
        "Blood 1",
        "Joint fluid",
        "Skin",
        "Blood 2",
        "Blood 3",
        "Lung",
        "Colon",
        "Uterus",
        "Ileum",
        "Rectum",
        "Sigmoid",
    ]
    z = tab1.pivot(index="program", columns="source", values="mean_r").loc[sig.index, source]
    a = p.panel(
        "A", [0, 0, 101, 103], "T cells, myeloid cells and a third lineage", (34, 19, 3, 20)
    )
    heat(p, a, z, "Mean r", -0.8, 0.8, (71, 8, 22, 2.5), xt=st)
    for start, end, n, col in [
        (0, 5, "NK", PURPLE),
        (5, 9, "B", BLUE),
        (9, 11, "EC", TEAL),
        (11, 13, "FB", GOLD),
    ]:
        a.plot([start + 0.15, end - 0.15], [-0.28, -0.28], lw=2, color=col, clip_on=False)
        a.text((start + end) / 2, -0.7, n, ha="center", va="bottom")
    a = p.panel("B", [101, 0, 82, 103], "Cross-study coordination", (33, 23, 12, 20))
    a.axvline(0, ls=":", lw=0.7, color="k")
    for i, (tag, x) in enumerate(sig.iterrows()):
        for j, (vals, col) in enumerate([(d.loc[tag], BLUE), (x, RED)]):
            dot(a, vals.mean_r, vals.lower, vals.upper, i + (j - 0.5) * 0.32, col, 3.1)
        a.text(1.06, i, f"{x.q:.3f}", transform=a.get_yaxis_transform(), va="center")
    a.text(1.19, 1.032, "q", ha="center", transform=a.transAxes, fontstyle="italic")
    a.set(
        xlim=(-0.04, 0.62),
        xticks=[0, 0.2, 0.4, 0.6],
        ylim=(len(z) - 0.5, -0.5),
        yticks=range(len(z)),
        yticklabels=z.index,
        xlabel="Mean r",
    )
    a.tick_params(axis="y", length=0)
    a.spines.left.set_visible(False)
    top(a, ["Discovery", "Held out"], [BLUE, RED], 1.095)
    a = p.panel("C", [0, 103, 63, 61], "Program replication", (14, 11, 4, 13))
    for t1, v1 in v.iterrows():
        a.scatter(
            d.loc[t1, "mean_r"],
            v1.mean_r,
            s=25,
            facecolor=TEAL if v1.q >= 0.05 else RED,
            edgecolors="white",
            linewidth=0.4,
        )
    for n1, pos, label in [
        ("IFN response", (0.477, 0.39), "IFN"),
        ("Early response", (0.28, 0.405), "Early"),
        ("Gut secretion", (0.075, 0.35), "Gut"),
    ]:
        a.annotate(
            label,
            (d.loc[n1, "mean_r"], v.loc[n1, "mean_r"]),
            pos,
            arrowprops=dict(arrowstyle="-", color="k", lw=0.5),
            ha="center",
        )
    a.set(
        xlim=(0, 0.51),
        ylim=(-0.1, 0.47),
        xticks=[0, 0.2, 0.4],
        yticks=[0, 0.2, 0.4],
        ylabel="Held-out r",
        xlabel="Discovery r",
    )
    a.axhline(0, ls=":", color="k", lw=0.6, zorder=-2)
    a.plot([0, 0.42], [0, 0.42], ls=":", color="k", lw=0.6, zorder=-2)
    top(a, ["q < 0.05", "Other"], [RED, TEAL], 1.005)
    matched = tab("matched").set_index("code")
    dist = pd.read_pickle(D / "private/matched.pkl")
    for j, (nm, code, col) in enumerate(
        [("IFN response", "PF004", PURPLE), ("Early response", "PF001", TEAL)]
    ):
        a = p.panel("DE"[j], [63 + 60 * j, 103, 60, 61], nm, (13, 11, 5, 13))
        v1 = matched.loc[code]
        ref = np.stack([v for (s, k), v in dist.items() if k == code]).mean(0)
        a.hist(ref, bins=np.linspace(0, 0.4, 35), color=PAL[15], edgecolor="white", linewidth=0.45)
        a.axvline(v1.mean_r, lw=1.8, color=col)
        a.set(
            xlabel="Mean r",
            ylabel="Matched sets",
            xticks=[0, 0.1, 0.2, 0.3, 0.4],
            xlim=(0, 0.4),
            ylim=(0, 172),
            yticks=[0, 50, 100, 150],
        )
        txt(a, 0.50, 1.062, f"Gene-set q = {v1.q_decoy:.3f}")
        a.text(0.329, 121, f"{v1.mean_r:.3f}", ha="right")
    di = tab("two_axes")
    e = tab("compare")
    for i, ss in enumerate(["Discovery", "Held out"]):
        a = p.panel("FG"[i], [51 * i, 164, 51, 65], ss, (13, 14, 3, 12))
        x = e[e.fold.eq(ss)]
        for y in x.itertuples():
            a.plot(
                [0, 1],
                [y.within, y.cross_r],
                color=TEAL if y.kind == "Structural" else BLUE,
                alpha=0.62,
                marker="o",
                ms=3,
                lw=0.8,
            )
        a.set(
            xticks=[0, 1],
            xticklabels=["Same", "Mixed"],
            ylabel="Mean r",
            ylim=(-0.45, 0.89),
            yticks=[-0.4, 0, 0.4, 0.8],
            xlim=(-0.37, 1.37),
        )
        a.axhline(0, ls=":", color="k", lw=0.6)
        txt(a, 0.5, 1.08, ["q < 0.0001", "q = 0.019"][i])
    a = p.panel("H", [102, 164, 81, 65], "IFN and early responses", (25, 14, 14, 12))
    a.axvline(0, c="k", lw=0.65, ls=":")
    x = di[di.measure.eq("difference") & di.fold.eq("Held out")].set_index("kind")
    for i, k in enumerate(["All", "Immune", "Structural"]):
        t = x.loc[k]
        dot(a, t["mean"], t.lower, t.upper, i, ["k", BLUE, TEAL][i], 5, t.q < 0.05)
        a.text(1.04, i, f"{t.q:.3f}", transform=a.get_yaxis_transform(), va="center")
    a.text(1.15, 1.005, "q", transform=a.transAxes, fontstyle="italic")
    a.set(
        xlabel="Same − mixed r",
        yticks=range(3),
        yticklabels=["All", "Immune", "Structural"],
        ylim=(2.5, -0.5),
        xticks=[-0.2, 0, 0.2, 0.4],
        xlim=(-0.2, 0.46),
    )
    a.tick_params(axis="y", length=0)
    a.spines.left.set_visible(False)
    top(a, ["Immune", "Structural"], [BLUE, TEAL], 1.035)
    p.save()


def S81():
    p = Page("S81", 226)
    d = tab("subtypes")
    h = d[d.fold == "Held out"].copy()
    order = [
        ("IFN", "IFN"),
        ("Early TF", "Early TF"),
        ("Cytokine", "Cytokine"),
        ("Early TF", "IFN"),
        ("Cytokine", "IFN"),
        ("Early TF", "Cytokine"),
    ]
    rows = [
        ("T.09", "MonoMac.01"),
        ("T.09", "MonoMac.03"),
        ("T.09", "MonoMac.04"),
        ("T.04", "MonoMac.01"),
        ("T.04", "MonoMac.04"),
        ("T.01", "MonoMac.01"),
        ("T.01", "MonoMac.03"),
        ("T.01", "MonoMac.04"),
        ("T.01", "MonoMac.05"),
        ("T.05", "MonoMac.01"),
        ("T.05", "MonoMac.03"),
        ("T.05", "MonoMac.04"),
        ("T.08", "MonoMac.04"),
    ]
    T = {"T.09": "FOXP3", "T.04": "LTB", "T.01": "CCR6", "T.05": "GZMK", "T.08": "TRDC"}
    M = {"MonoMac.01": "VCAN", "MonoMac.03": "FOLR2", "MonoMac.04": "CXCL8", "MonoMac.05": "C1QA"}
    z = h.pivot(index=["T_id", "MonoMac_id"], columns=["first", "second"], values="mean_r").loc[
        rows, order
    ]
    f = h.pivot(index=["T_id", "MonoMac_id"], columns=["first", "second"], values="q").loc[
        rows, order
    ]
    yt = [T[i] + "+ / " + M[j] + "+" for i, j in rows]
    xt = ["IFN", "Early TF", "Cytokine", "TF / IFN", "Cyt. / IFN", "TF / Cyt."]
    a = p.panel("A", [0, 0, 94, 108], "T and myeloid subtype pairs", (36, 16, 5, 22))
    heat(p, a, z, "Mean r", -0.7, 0.7, (55, 7.2, 24, 2.7), xt=xt, yt=yt)
    for i, j in zip(*np.where(f.values < 0.05)):
        a.plot(j + 0.5, i + 0.5, "o", mfc="white", mec="k", ms=4, mew=0.65)
    a.axvline(3, lw=1.1, color="k")
    a.set_ylabel("T cell / myeloid marker")
    for i, sc in enumerate(["Lineage", "Subtype"]):
        a = p.panel(
            "BC"[i],
            [94, 54 * i, 89, 54],
            ["T cells and monocytes or macrophages", "Within named subtype pairs"][i],
            (20, 12, 14, 12),
        )
        y = tab("lineages")
        y = y[(y.scope == sc) & (y.measure == "Mean")]
        a.axvline(0, lw=0.6, c="k", ls=":")
        for j, (k, l) in enumerate(order):
            for w, (tag, col) in enumerate([("Discovery", BLUE), ("Held out", RED)]):
                r = y[(y.fold == tag) & (y["first"] == k) & (y.second == l)].iloc[0]
                dot(a, r.mean_r, r.lo, r.hi, j + 0.36 * (w - 0.5), col, 3.2, r.q < 0.05)
                if w:
                    a.text(1.04, j, f"{r.q:.3f}", va="center", transform=a.get_yaxis_transform())
        a.text(1.15, 1.04, "q", transform=a.transAxes)
        a.set(
            xticks=[-0.2, 0, 0.2, 0.4, 0.6],
            xlim=(-0.2, 0.7),
            yticks=range(6),
            yticklabels=xt,
            ylim=(5.55, -0.55),
            xlabel="Mean r",
        )
        a.tick_params(axis="y", length=0)
        a.spines.left.set_visible(False)
        top(a, ["Discovery", "Held out"], [BLUE, RED], 1.018)
    # Points give residuals under one fixed gene allocation, not the average of the two orientations.
    r = pd.read_table(D / "private/residuals.tsv")
    proj = ["GSE298578", "GSE194078", "GSE296117", "2b81ecc4-6ee"]
    for i, k in enumerate(proj):
        y = r[r.source.eq(k)]
        a = p.panel(
            "DEFG"[i],
            [i * 45.75, 108, 45.75, 58],
            ["PBMC 1", "PBMC 2", "Joint fluid", "Endometrium"][i],
            (14, 14, 3, 13),
        )
        x0 = y.T_first.to_numpy()
        y0 = y.M_second.to_numpy()
        rho = np.dot(x0, y0)
        a.axhline(0, color="k", lw=0.45, ls=":")
        a.axvline(0, color="k", lw=0.45, ls=":")
        a.scatter(x0, y0, s=22, color=PURPLE, edgecolors="white", linewidths=0.25)
        a.plot([min(x0), max(x0)], [min(x0) * rho, max(x0) * rho], lw=1, color=PURPLE, zorder=0)
        a.set(
            xticks=[-0.5, 0, 0.5],
            yticks=[-0.5, 0, 0.5],
            xlim=(-0.8, 0.8),
            ylim=(-0.8, 0.8),
            xlabel="FOXP3+ IFN",
            ylabel="VCAN+ IFN",
        )
        txt(a, 0.5, 1.09, f"r = {rho:.2f}, n = {len(x0)}")
    a = p.panel("H", [0, 166, 100, 60], "Coordinated subtype pairs", (35, 14, 14, 13))
    z = h[h.q < 0.05].sort_values("mean_r", ascending=False)
    ticks = []
    for j, f in enumerate(z.itertuples()):
        for w, (tag, col) in enumerate([("Discovery", BLUE), ("Held out", RED)]):
            y = d[
                (d.fold == tag)
                & (d.T_id == f.T_id)
                & (d.MonoMac_id == f.MonoMac_id)
                & (d["first"] == f.first)
                & (d.second == f.second)
            ].iloc[0]
            dot(a, y.mean_r, y.lo, y.hi, j + 0.29 * (w - 0.5), col, 4.2)
        ticks.append(T[f.T_id] + "+ / " + M[f.MonoMac_id] + "+\n" + f.first)
        a.text(1.06, j, f"{f.q:.3f}", transform=a.get_yaxis_transform(), va="center")
    a.set(
        yticks=range(3),
        yticklabels=ticks,
        xticks=[0, 0.2, 0.4, 0.6, 0.8],
        xlim=(0, 0.86),
        ylim=(2.55, -0.55),
        xlabel="Mean r",
    )
    a.text(1.15, 1.02, "q", transform=a.transAxes)
    a.tick_params(axis="y", length=0)
    a.spines.left.set_visible(False)
    top(a, ["Discovery", "Held out"], [BLUE, RED], 1.035)
    a = p.panel("I", [100, 166, 83, 60], "FOXP3+ / VCAN+ IFN contrast", (26, 14, 14, 13))
    z = tab("comparison")
    a.axvline(0, c="k", ls=":", lw=0.6)
    for j, k in enumerate(["other_T", "other_myeloid", "other_both"]):
        for w, (tag, col) in enumerate([("Discovery", BLUE), ("Held out", RED)]):
            y = z[(z.fold == tag) & (z.comparison == k)].iloc[0]
            dot(a, y.delta, y.lo, y.hi, j + 0.30 * (w - 0.5), col, 4, y.q < 0.05)
        a.text(1.04, j, f"{y.q:.3f}", transform=a.get_yaxis_transform(), va="center")
    a.text(1.14, 1.02, "q", transform=a.transAxes)
    a.set(
        yticks=range(3),
        yticklabels=["Other T cells", "Other myeloid", "Both other"],
        xlim=(-0.26, 0.44),
        xticks=[-0.2, 0, 0.2, 0.4],
        ylim=(2.55, -0.55),
        xlabel="Difference in r",
    )
    a.tick_params(axis="y", length=0)
    a.spines.left.set_visible(False)
    top(a, ["Discovery", "Held out"], [BLUE, RED], 1.035)
    p.save()


if __name__ == "__main__":
    S80()
    S81()
