"""Re-export only the two plates with cropped data. Leave upstream scripts and data untouched."""

from paths59 import *
import sys, shutil
import pymupdf as pdf

key = "7"
assert key in ("6", "7")
sys.path[:0] = list(map(str, [S, V] if key == "6" else [B, W]))
import himofig, qa_pdf

himofig.HERE = H


def emit(page):
    page.name = "Fig" + key
    page.dir = H / "output" / page.name
    page.save()
    f = page.dir / (page.name + ".pdf")
    errs, checks, _ = qa_pdf.audit(page.name, H / "output")
    print(errs[:8], checks[0])
    shutil.copyfile(f, H / f.name)
    with pdf.open(f) as d:
        assert len(d) == 1
        fonts = [x[3] for x in d[0].get_fonts()]
        print(fonts)
        assert all("Arial" in ft for ft in fonts)
        d[0].get_pixmap(matrix=pdf.Matrix(1.85, 1.85)).save(H / (page.name + ".png"))


from figures import *


def second():
    p = Page("S92", 247)
    for i, (name, d) in enumerate(pd.read_pickle(P / "region.pkl")):
        x = i * 92
        a = p.panel(
            "AB"[i],
            (x, 0, 91, 61),
            name + " · " + str(d.pid.nunique()) + " participants",
            (14, 9, 21, 12),
        )
        y = d[["IFN", "S100", "injury"]]
        y = y - y.groupby(d.visit_key).transform("mean")
        y = y.iloc[np.argsort(np.abs(y.injury.to_numpy()))]
        y["injury"] = np.sign(y.injury) * np.sqrt(np.abs(y.injury))
        pal = LinearSegmentedColormap.from_list("injury", [BLUE, PAL[14], "#e1e4e1", PAL[5], RED])
        a.axhline(0, c="black", lw=0.5, ls="--")
        a.axvline(0, c="black", lw=0.5, ls="--")
        cm = a.scatter(
            y.IFN,
            y.S100,
            c=y.injury,
            cmap=pal,
            vmin=-0.84,
            vmax=0.84,
            edgecolors="black",
            linewidth=0.16 if i == 0 else 0.09,
            s=[13, 6][i],
            alpha=[1, 0.85][i],
        )
        ax = p.sub((x + 73, 12.5, 2, 32))
        cb = p.fig.colorbar(
            cm, cax=ax, ticks=np.sqrt(0.1) * np.array([-np.sqrt(5), -1, 0, 1, np.sqrt(5)])
        )
        cb.ax.set_yticklabels(["−0.5", "−0.1", "0", "0.1", "0.5"])
        cb.ax.set_title("Δ injury", pad=3, fontsize=9, weight="normal", x=1.8)
        cb.outline.set_visible(False)
        cb.solids.set_rasterized(False)
        a.set(xlabel="Regional ΔIFN (SD)", ylabel="Regional ΔS100 (SD)")
        a.xaxis.set_major_locator(MaxNLocator(nbins=5))
        a.yaxis.set_major_locator(MaxNLocator(nbins=5))
        b = p.panel("CD"[i], (x, 61, 91, 62), name + " · joint model", (29, 10, 16, 12))
        t = out("injury")
        r = t[(t.study == name) & (t.test == "Joint injury on scores") & (t["mask"] == "Full")]
        c = out("composition")
        c = c[(c.study == name) & (c.program.isin(["IFN", "S100"]))]
        lab = [
            k + " · " + j
            for j in ["All", "CD", "UC", "Markers", "Trimmed"]
            for k in ["IFN", "S100"]
        ]
        forest(b, pd.concat([r, c]), lab, (-0.19, 0.25), "Injury per program SD", [PURPLE, RED] * 5)
        b.set_xticks([-0.1, 0, 0.1, 0.2])
    e = p.panel("E", (0, 123, 91, 54), "Between-site concordance", (30, 10, 16, 12))
    j = out("regional").query("mask=='Full'")
    forest(
        e,
        j,
        [k + " · " + j for k in ["IBDome", "MSCCR"] for j in ["IFN", "S100", "Δ"]],
        (-0.6, 0.77),
        "Concordance or difference",
        [PURPLE, RED, TEAL] * 2,
    )
    e.set_xticks([-0.5, 0, 0.5])
    f = p.panel("F", (92, 123, 91, 54), "Marker-adjusted injury slopes", (28, 10, 16, 12))
    v = out("adjusted").set_index(["gene", "study"])
    ix = [(g, d) for g in ("LGALS2", "S100A8", "KCNJ15", "LAMP3") for d in ["IBDome", "MSCCR"]]
    forest(
        f,
        v.loc[ix],
        [k + " · " + d[0] for k, d in ix],
        (-2.10, 3.14),
        "Gene SD per unit injury",
        [BLUE, TEAL] * 4,
    )
    f.set_xticks([-2, -1, 0, 1, 2, 3])
    a = p.panel("G", (0, 177, 109, 70), "Gut and blood expression", (31, 10, 16, 12))
    v = out("paired")
    v = v[v.program != "IFN_minus_S100"]
    lbl = ["MSCCR", "Crohn W0", "Crohn W6", "Crohn W22", "All cells", "T cells", "Mono/mac"]
    a.set_xlim(-0.4, 0.7)
    a.set_ylim(6.58, -0.58)
    a.set_yticks(np.arange(7), lbl)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    a.axvline(0, c="black", lw=0.65, ls="--")
    a.axhline(3.5, c="black", lw=0.5)
    a.text(1.05, 1.03, "q", ha="left", va="bottom", weight="bold", transform=a.transAxes)
    for j, k in enumerate(v.itertuples()):
        c = [PURPLE, RED][j % 2]
        m = j // 2 + 0.232 * (2 * (j % 2) - 1)
        a.plot([k.lo, k.hi], [m, m], lw=1.2, c=c)
        a.plot(k.estimate, m, "o", c=c)
        a.text(1.05, m, sig(k.q), va="center", transform=a.get_yaxis_transform())
    a.set_xlabel("Spearman ρ")
    a.legend(
        handles=[
            Line2D([], [], color=c, marker="o", label=k)
            for c, k in [(PURPLE, "IFN"), (RED, "S100")]
        ],
        loc="lower center",
        bbox_to_anchor=(0.69, 1.0),
        ncol=2,
        handlelength=1.1,
        columnspacing=0.8,
    )
    a.text(
        -0.40,
        5,
        "IBDverse",
        rotation=90,
        ha="center",
        va="center",
        transform=a.get_yaxis_transform(),
    )
    b = p.panel("H", (109, 177, 74, 70), "Paired contrast", (19, 10, 16, 12))
    u = out("paired").query('program=="IFN_minus_S100"')
    forest(b, u, ["n = " + str(k) for k in u.people], (-0.65, 0.75), "IFN minus S100", [TEAL] * 7)
    b.axhline(3.5, c="black", lw=0.5)
    b.set_xticks([-0.5, 0, 0.5])
    b.set_ylim(6.58, -0.58)
    for a in [p.fig.axes[2], p.fig.axes[5]]:
        a.axhline(5.5, c="black", lw=0.45)
    finish(p)


finish = emit
second()
