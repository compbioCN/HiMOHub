from analysis import *
from himofig import Page, BLUE, RED, PAL, TEAL, GOLD, PURPLE, plt, mpl
import qa_pdf

c, f, F, p, P = pd.read_pickle(Q / "trial.pkl")
u, v = F - f, P - p
m, y, g = pd.read_pickle(Q / "scores.pkl")
page = Page("S73", 243)
rng = np.random.default_rng(324)
t = read("trajectories")
ty = "Type 2 trio"
ba = "Basal keratins"
ext = "External axis"


def qv(q):
    return "<0.001" if q < 0.001 else "%.3f" % q


def tex(x, y, s, **kw):
    page.fig.text(x / 183, 1 - y / 243, s, ha="center", **kw)


def heat(A, V, labels, lim, box, unit):
    cm = mpl.colors.LinearSegmentedColormap.from_list("rna", [BLUE, PAL[15], "white", PAL[11], RED])
    im = A.imshow(V, cmap=cm, vmin=-lim, vmax=lim, aspect="auto")
    A.set_yticks(range(len(labels)), labels)
    A.set_xticks([])
    A.tick_params(length=0)
    for s in A.spines.values():
        s.set_visible(False)
    bar = page.fig.colorbar(im, cax=page.sub(box), orientation="horizontal", ticks=[-lim, 0, lim])
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, pad=1)
    tex(box[0] + box[2] + 13, box[1] + 3, unit)


def forest(A, V, labels, colors, lim, title):
    A.axvline(0, c="#A6BACC", lw=0.8)
    for i, (_, h) in enumerate(V.iterrows()):
        A.errorbar(
            h.beta,
            i,
            xerr=[[h.beta - h.lo], [h.hi - h.beta]],
            fmt="o",
            c=colors[i],
            ms=4,
            capsize=1.8,
            lw=1,
        )
        A.text(1.04, i, qv(h.q), transform=A.get_yaxis_transform(), va="center")
    A.text(1.10, 1.02, "q", weight="bold", transform=A.transAxes)
    A.set(ylim=(len(V) - 0.42, -0.54), xlim=lim, xlabel=title)
    A.set_yticks(range(len(labels)), labels)
    A.tick_params(axis="y", length=0)


def trialplot():
    k = [
        "Steroid response",
        ba,
        "Ciliary assembly",
        ty,
        "Mast cell RNA",
        "Goblet secretion",
        "Eosinophil signals",
        ext,
    ]
    labels = [
        "Steroid RNA",
        "KRT5/15/19",
        "Cilia",
        "Type 2",
        "Mast cells",
        "Goblet cells",
        "Eosinophils",
        "Asthma axis",
    ]
    A = page.panel("A", (0, 0, 98, 62), "Bronchial brushings at week 1", (23, 14, 3, 10))
    V = pd.concat([u.sort_values(ty), v.sort_values(ty)])[k].T
    heat(A, V, labels, 2, (36, 54, 25, 2), "Change (SD)")
    A.axvline(18.5, lw=1.3, color="white")
    tex(44, 11.8, "Fluticasone  19")
    tex(80, 11.8, "Placebo  13")
    B = page.panel("B", (98, 0, 85, 62), "Treatment effects", (23, 10, 14, 12))
    forest(
        B,
        t.query("contrast=='Treatment contrast'").set_index("feature").loc[k],
        labels,
        [TEAL, TEAL, TEAL, RED, RED, RED, RED, PURPLE],
        (-1.5, 2.6),
        "Change vs placebo (SD)",
    )
    C = page.panel("C", (0, 63, 63, 56), "Paired RNA changes", (15, 9, 4, 12))
    C.axvline(0, color="#99B4C4", lw=0.8)
    C.axhline(0, color="#99B4C4", lw=0.8)
    for a, col, b in [(u, RED, "Fluticasone"), (v, BLUE, "Placebo")]:
        C.scatter(a[ty], a[ba], s=17, c=col, label=b, lw=0.2, edgecolor="white")
    C.set(
        xlabel="Type 2 change (SD)",
        ylabel="KRT change (SD)",
        xticks=[-2, -1, 0, 1],
        yticks=[-1, 0, 1, 2],
        xlim=(-2.5, 1.5),
        ylim=(-1.2, 2.2),
    )
    D = page.panel("D", (63, 63, 57, 56), "Divergent responses", (15, 9, 2, 12))
    D.axhline(0, color="#A2B5C6", lw=0.75)
    for j, (a, col) in enumerate([(u, RED), (v, BLUE)]):
        h = a[ba] - a[ty]
        D.scatter(j + rng.uniform(-0.12, 0.12, len(h)), h, c=col, s=11, lw=0)
        _, _, b, l, m0, _ = test(h)
        D.errorbar(j + 0.21, b, [[b - l], [m0 - b]], fmt="s", ms=3, capsize=1.8, c="k", lw=0.85)
    D.set(
        ylabel="KRT minus type 2 (SD)",
        xlim=(-0.42, 1.55),
        xticks=[0, 1],
        xticklabels=["Active", "Placebo"],
        ylim=(-1.4, 3.5),
        yticks=[-1, 0, 1, 2, 3],
    )
    D.text(0.56, 2.95, "q < 0.001", ha="center")
    E = page.panel("E", (120, 63, 63, 56), "External asthma axis", (14, 9, 4, 12))
    E.axhline(0, c="#99B4C4", lw=0.8)
    for j, (a, label, h) in enumerate(
        [("Active", "Fluticasone", RED), ("Placebo", "Placebo", BLUE)]
    ):
        r = t[t.feature.eq(ext)].set_index("contrast").loc[[a + " baseline", a + " week 1"]]
        E.errorbar(
            np.arange(2) + 0.08 * (2 * j - 1),
            r.beta,
            [r.beta - r.lo, r.hi - r.beta],
            fmt="o-",
            c=h,
            label=label,
            lw=1.2,
            capsize=2,
        )
    E.set(
        ylabel="vs healthy (SD)",
        xticks=[0, 1],
        xticklabels=["Baseline", "Week 1"],
        xlim=(-0.35, 1.35),
        ylim=(-0.15, 3.45),
        yticks=[0, 1, 2, 3],
    )
    E.legend(loc="upper center", handlelength=1)


def extended():
    a = read("retained").query("q<.05").sort_values("week1")
    F0 = page.panel("F", (0, 120, 79, 70), "Airway RNA across studies", (23, 13, 4, 12))
    d = read("transfer")
    cols = [
        ("Bronchial", "Asthma"),
        ("Nasal", "Asthma"),
        ("Large airway", "Off ICS"),
        ("Large airway", "On ICS"),
        ("Central", "Severe"),
        ("Peripheral", "Severe"),
    ]
    matrix = lambda key: d.pivot(index="gene", columns=["site", "group"], values=key).loc[
        a.gene, cols
    ]
    heat(F0, matrix("beta"), a.gene, 1, (17, 181, 24, 2), "log2 FC")
    rr, cc = np.where(matrix("q").values < 0.05)
    F0.scatter(cc, rr, c="black", s=5)
    for j, z in enumerate(["Br", "Ns", "Off", "On", "Ct", "Pe"]):
        tex(27.33 + 8.667 * j, 131, z)
    for j in [1.5, 3.5]:
        F0.axvline(j, c="white", lw=1.1)
    A = page.panel("G", (79, 120, 104, 70), "Genes altered at both visits", (22, 13, 14, 12))
    A.axvline(0, c="#A3BAC4", lw=0.8)
    for j, h in enumerate(a.itertuples()):
        for var, col, dx, label in [
            ("start", BLUE, -0.18, "Baseline"),
            ("week1", RED, 0.18, "Week 1"),
        ]:
            A.barh(j + dx, getattr(h, var), height=0.34, color=col, label=label if not j else None)
        A.text(1.04, j, qv(h.q), transform=A.get_yaxis_transform(), va="center")
    A.text(1.12, 1.04, "q", transform=A.transAxes, weight="bold")
    A.set(
        yticks=range(len(a)),
        yticklabels=a.gene.tolist(),
        ylim=(len(a) - 0.4, -0.65),
        xlim=(-1.35, 1.98),
        xlabel="log2 fold change vs healthy",
        xticks=[-1, 0, 1],
    )
    A.tick_params(axis="y", length=0)
    A.legend(
        ncol=2, bbox_to_anchor=(0.5, 1.17), loc="upper center", handlelength=1, columnspacing=0.9
    )


def independent():
    a = m[(m.study == "GSE41861") & (m.state == "Asthma")]

    def tab(site):
        z = a[a.site == site]
        return y.loc[z.index].set_axis(z.key)

    n, b = tab("Nasal"), tab("Bronchial")
    ix = n.index.intersection(b.index)
    for i, k in enumerate([ty, "Goblet secretion"]):
        A = page.panel(
            "HI"[i], (54 * i, 191, 54, 52), ["Type 2 RNA", "Goblet cell RNA"][i], (14, 9, 3, 12)
        )
        x = n.loc[ix, k]
        z = b.loc[ix, k]
        h = read("paired").query("study=='GSE41861' and group=='Asthma' and feature==@k").iloc[0]
        A.scatter(x, z, c=[TEAL, PURPLE][i], s=10, lw=0)
        A.plot(np.sort(x), np.polyval(np.polyfit(x, z, 1), np.sort(x)), c="k", lw=0.75)
        A.set(xlabel="Nasal (SD)", ylabel="Bronchial (SD)", ylim=(z.min() - 0.27, z.max() + 1.18))
        A.text(0.5, 0.89, "r = %.2f, q = " % h.r + qv(h.q), transform=A.transAxes, ha="center")
    J = page.panel("J", (108, 191, 75, 52), "Maintenance therapy", (23, 10, 15, 12))
    k = [ty, ba, "Mast cell RNA", "Goblet secretion", "Steroid response"]
    r = (
        read("airways")
        .query("study=='GSE179156' and reference=='Off ICS'")
        .set_index("feature")
        .loc[k]
    )
    forest(
        J,
        r,
        ["Type 2", "KRT5/15/19", "Mast cells", "Goblet cells", "Steroid RNA"],
        [RED, TEAL, RED, RED, TEAL],
        (min(r.lo) - 0.12, max(r.hi) + 0.12),
        "On vs off ICS (SD)",
    )


if __name__ == "__main__":
    trialplot()
    extended()
    independent()
    page.save()
    issues, docs, images = qa_pdf.audit("S73", page.dir.parent)
    (Q / "layout.txt").write_text(str(docs) + "\n" + str(issues) + "\n" + str(images))
    print(issues[:20])
