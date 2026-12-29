from read import *
from himofig import *
from matplotlib.lines import Line2D
import qa_pdf


def tab(k):
    return pd.read_table(O / f"Clinical28_{k}.tsv", keep_default_na=False)


def no(a):
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


def top(a, t):
    a.text(0.5, 1.035, t, transform=a.transAxes, ha="center", va="bottom")


def leg(a, labels, colors):
    a.legend(
        [Line2D([], [], marker="o", ls="", ms=5, c=c) for c in colors],
        labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 1),
        ncol=len(labels),
        handletextpad=0.12,
        handlelength=0.85,
        columnspacing=0.55,
        borderaxespad=0,
    )


def qstr(v):
    return "q < 0.001" if v < 0.001 else f"q = {v:.3f}"


def forest(a, vs, labels, values, lim, ticks, name, col=PURPLE, ref=0):
    a.axvline(ref, c="black", ls=":", lw=0.65)
    for i, (r, label) in enumerate(zip(vs, labels)):
        c = col[i] if isinstance(col, list) else col
        a.hlines(i, r.lo, r.hi, lw=1.35, color=c)
        a.plot(r[values], i, "o", mfc=c if r.q < 0.05 else "white", mec=c, ms=5)
    a.set(
        yticks=range(len(labels)),
        yticklabels=labels,
        xlim=lim,
        xticks=ticks,
        ylim=(len(labels) - 0.42, -0.58),
        xlabel=name,
    )
    no(a)


def save(p):
    p.save()
    flags, docs, _ = qa_pdf.audit(p.name, p.dir.parent)
    print("Checked", len(docs), "PDFs", flags[:12])


def build():
    p = Page("S82", 236)
    x, w = pd.read_pickle(P / "patients.pkl")[0]
    raw, _, z = pd.read_pickle(P / "models.pkl")["Full"]
    r = raw[raw.nancy.notna()].copy()
    ids = x.index[x.Blood.notna()]
    val = x.loc[ids].copy()
    val["Tissue"] = z.loc[r.index, "S100"].groupby(r.pid).max()
    assert val.Marker.corr(val.Tissue) > 0.999
    a = p.panel("A", (0, 0, 61, 58), "Endoscopic remission", (13, 16, 4, 13))
    v = x.query("remission")
    leg(a, ["Nancy 0–1", "Nancy 2–4"], [PAL[15], RED])
    for i, (k, u) in enumerate([("IBD", v), ("UC", v[v.dx == "UC"]), ("CD", v[v.dx == "CD"])]):
        n = int(u.active.sum())
        m = len(u) - n
        for y, h, c, t in [(0, n / len(u), RED, n), (n / len(u), m / len(u), PAL[15], m)]:
            a.bar(i, h * 100, bottom=y * 100, width=0.65, color=c)
            a.text(i, (y + h * 0.5) * 100, str(t), va="center", ha="center")
    a.set(
        xticks=range(3),
        xticklabels=["IBD", "UC", "CD"],
        ylabel="Patients (%)",
        ylim=(0, 100),
        yticks=[0, 50, 100],
        xlim=(-0.52, 2.52),
    )
    for j, (k, col) in enumerate([("Tissue", RED), ("Blood", BLUE)]):
        a = p.panel("BC"[j], (61 + 61 * j, 0, 61, 58), k + " S100A8/A9", (12, 16, 4, 13))
        h = val.assign(bucket=pd.cut(val.nancy, [-1, 1, 2, 4], labels=["0–1", "2", "3–4"]))
        for i, (_, v) in enumerate(h.groupby("bucket", observed=True)):
            a.scatter(
                i + np.random.default_rng(i).uniform(-0.265, 0.265, len(v)),
                v[k],
                s=7,
                color=col,
                alpha=0.53,
                lw=0,
            )
            lo, b, hi = np.quantile(v[k], [0.25, 0.5, 0.75])
            a.vlines(i, lo, hi, color="black", lw=1.1)
            a.hlines(b, i - 0.26, i + 0.26, color="k", lw=1.5)
        a.set(
            xlim=(-0.52, 2.52),
            xticks=range(3),
            xticklabels=["0–1", "2", "3–4"],
            xlabel="Nancy index",
            ylabel="RNA score (s.d.)",
        )
        if j == 0:
            a.set(yticks=[-1, 1, 3, 5, 7], ylim=(-1.65, 7.1))
        top(a, "Paired patients (472)")
    for j, (sc, lab) in enumerate(
        [("All", "Matched patients"), ("Remission", "Endoscopic remission")]
    ):
        a = p.panel("DE"[j], (61 * j, 58, 61, 62), lab, (12, 15, 5, 13))
        d = tab("roc").query("version=='Full' and family=='Matched Blood' and scope==@sc")
        u = (
            tab("auc")
            .query("version=='Full' and family=='Matched Blood' and scope==@sc")
            .set_index("model")
        )
        s = tab("gain").query("version=='Full' and family=='Matched Blood' and scope==@sc").iloc[0]
        a.plot([0, 1], [0, 1], ls=":", lw=0.7, c="k")
        for k, c, f in [("Marker", RED, "Tissue"), ("Blood", BLUE, "Blood")]:
            g = d[d.model == k]
            a.plot(g.fpr, g.tpr, c=c, lw=1.45, label=f + " %.3f" % u.loc[k, "auc"])
        a.set(
            xlabel="False positive rate",
            ylabel="True positive rate",
            xlim=(-0.02, 1.02),
            ylim=(-0.02, 1.02),
            xticks=[0, 0.5, 1],
            yticks=[0, 0.5, 1],
        )
        a.legend(
            loc="lower right",
            handlelength=1.05,
            labelspacing=0.15,
            borderpad=0.12,
            handletextpad=0.24,
        )
        top(a, "n = " + str(s.people) + ", " + qstr(s.q))
    a = p.panel("F", (122, 58, 61, 62), "Diagnosis in remission", (18, 16, 4, 13))
    leg(a, ["Tissue", "Blood"], [RED, BLUE])
    d = tab("matched_auc").query("test=='By diagnosis' and scope=='Remission'")
    for j, (dx, nn) in enumerate([("UC", 45), ("CD", 86)]):
        for i, (k, c) in enumerate([("Tissue", RED), ("Blood", BLUE)]):
            e = d.query("diagnosis==@dx and source==@k").iloc[0]
            y = 2 * j + i * 0.6
            a.hlines(y, e.lo, e.hi, color=c, lw=1.35)
            a.plot(e.auc, y, "o", color=c, ms=5)
        t = (
            tab("matched")
            .query("test=='By diagnosis' and scope=='Remission' and diagnosis==@dx")
            .iloc[0]
        )
        a.text(0.72, 2 * j + 1.17, qstr(t.q), ha="center", va="center")
    a.axvline(0.5, c="k", lw=0.65, ls=":", zorder=-1)
    a.set(
        xticks=[0.25, 0.5, 0.75, 1],
        yticks=[0.3, 2.3],
        yticklabels=["UC (45)", "CD (86)"],
        xlim=(0.225, 1.025),
        ylim=(3.67, -0.36),
        xlabel="AUROC",
    )
    no(a)
    a = p.panel("G", (0, 120, 61, 59), "Discordant biopsies", (13, 15, 4, 13))
    seg = r.loc[r.pid.isin(w.query("remit==1").pid)]
    pairs = z.loc[seg.index, "S100"].groupby([seg.pid, seg.nancy.ge(2)]).mean().unstack()
    assert len(pairs) == 32
    for u0, u1 in pairs.to_numpy():
        a.plot(
            [0, 1], [u0, u1], color=RED if u1 > u0 else BLUE, lw=0.8, alpha=0.75, marker="o", ms=2.5
        )
    a.set(
        xticks=[0, 1],
        xticklabels=["0–1", "2–4"],
        xlim=(-0.25, 1.25),
        xlabel="Local Nancy index",
        ylabel="Tissue RNA (s.d.)",
    )
    top(a, "32 in remission")
    a = p.panel("H", (61, 120, 61, 59), "Biopsy concordance", (21, 15, 5, 13))
    h = tab("local").query("version=='Full' and model=='Marker'").set_index("scope")
    forest(
        a,
        [h.loc[k] for k in ["All", "UC", "CD", "Remission"]],
        ["All (189)", "UC (66)", "CD (123)", "Rem. (32)"],
        "concordance",
        (0.45, 1),
        [0.5, 0.75, 1],
        "Concordance",
        RED,
        0.5,
    )
    top(a, "All q < 0.001")
    a = p.panel("I", (122, 120, 61, 59), "Sites in remission", (22, 16, 4, 13))
    leg(a, ["Tissue", "Blood"], [RED, BLUE])
    d = tab("site").query("scope=='Remission'")
    for j, r in enumerate(d.itertuples()):
        a.hlines(j, r.blood, r.tissue, color="#8AB6D6", lw=1.4)
        a.plot(r.tissue, j, "o", color=RED, ms=5)
        a.plot(r.blood, j, "o", color=BLUE, ms=5)
        a.text(0.73, j + 0.32, qstr(r.q), ha="center", va="center")
    a.axvline(0.5, c="k", lw=0.65, ls=":", zorder=-1)
    a.set(
        xticks=[0.4, 0.6, 0.8, 1],
        yticks=[0, 1],
        yticklabels=["Ileum (107)", "Rectum (87)"],
        xlim=(0.35, 1.02),
        ylim=(1.65, -0.36),
        xlabel="AUROC",
    )
    no(a)
    a = p.panel("J", (0, 179, 93, 57), "Tissue RNA versus blood and stool", (28, 16, 6, 13))
    d = tab("gain").query("version=='Full' and group=='Blood'")
    leg(a, ["All", "Remission"], [TEAL, PURPLE])
    for i, k in enumerate(["Blood", "CRP", "Calprotectin"]):
        for j, (lab, c) in enumerate([("All", TEAL), ("Remission", PURPLE)]):
            t = d.query("scope==@lab and comparator==@k").iloc[0]
            yy = i + j * 0.33
            a.hlines(yy, t.lo, t.hi, color=c, lw=1.35)
            a.plot(t.gain, yy, "o", mfc=c if t.q < 0.05 else "white", mec=c, ms=5)
    a.axvline(0, c="k", ls=":", lw=0.65)
    a.set(
        yticks=[0.165, 1.165, 2.165],
        yticklabels=["Blood RNA", "CRP", "Fecal CP"],
        xlim=(-0.10, 0.70),
        xticks=[0, 0.2, 0.4, 0.6],
        ylim=(2.75, -0.44),
        xlabel="AUROC difference",
    )
    no(a)
    a = p.panel("K", (93, 179, 90, 57), "Tissue versus blood RNA in remission", (36, 15, 5, 13))
    d = tab("matched").query("scope=='Remission' and diagnosis=='IBD'").set_index("test")
    labs = ["All sites NonI", "Score zero", "Study thresholds", "Mean RNA"]
    forest(
        a,
        [d.loc[k] for k in labs],
        ["Quiet sites (95)", "Score 0 (119)", "Study scores (131)", "Mean RNA (131)"],
        "gain",
        (-0.05, 0.51),
        [0, 0.2, 0.4],
        "AUROC difference",
        PURPLE,
    )
    top(a, "All q < 0.005")
    save(p)


if __name__ == "__main__":
    build()
