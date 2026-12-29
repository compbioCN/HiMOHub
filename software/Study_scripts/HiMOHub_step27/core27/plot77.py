from plot3 import *


def plot():
    p = Page("S77", 242)
    x = tab("shifts")
    cols = [EPI, MY, "#B4A2CC"]
    k = ["IBD IN", "IBD II", "PsO day 14", "PsO week 28", "SSc TOFA", "RA fluid"]
    labs = ["IBD resolved", "IBD active", "PsO day 14", "PsO wk 28", "SSc wk 6", "RA fluid"]
    for i, (name, title) in enumerate(
        zip(
            ["S100A8 + S100A9", "Epithelial stress reduced", "S100 response reduced"],
            ["S100A8/A9", "Stress without A8/A9", "S100 without A8/A9"],
        )
    ):
        l = 25 if not i else 5
        a = p.panel("ABC"[i], [(0, 75, 129)[i], 0, 75 if not i else 54, 72], title, (l, 16, 4, 13))
        t = x[x.program == name].pivot(
            index=["visit", "context"], columns="lineage", values="share"
        )
        for j, c in enumerate(k):
            for b, v in enumerate(["before", "after"]):
                if (v, c) not in t.index:
                    continue
                sub = t.loc[v, c] if False else t.loc[(v, c), :]
                a0 = sub.Epithelial
                a1 = sub.MonoMac
                m = 0
                for val, col in zip([a0, a1, 1 - a0 - a1], cols):
                    a.barh(j + (b - 0.5) * 0.36, val * 100, left=m, height=0.32, color=col)
                    m += val * 100
        if i == 1:
            a.text(50, 5, "×", ha="center", va="center")
        a.set(
            xlim=(0, 100),
            ylim=(5.5, -0.55),
            xticks=[0, 50, 100],
            yticks=range(6),
            yticklabels=labs if i == 0 else [""] * 6,
            xlabel="RNA share (%)",
        )
        axis(a)
        top(a, ["Epi", "Myeloid", "Other"], cols)
    d = tab("within")
    for i, (metric, t) in enumerate(
        [
            ("Epi", "Stress coexpression"),
            ("Myeloid", "Myeloid coexpression"),
            ("Difference", "Within-cell contrast"),
        ]
    ):
        a = p.panel(
            "DEF"[i],
            [(0, 73, 128)[i], 72, 73 if not i else 55, 51],
            t,
            (21 if not i else 5, 15, 5, 13),
        )
        a.axvline(0, lw=0.7, c="k", ls=":")
        codes = ["GSE282122", "GSE278330", "GSE228421", "GSE302339"]
        for j, c in enumerate(["Epithelial", "MonoMac"]):
            for m, k0 in enumerate(codes):
                v = d.query("metric==@metric and study==@k0 and lineage==@c").iloc[0]
                col = cols[j]
                b = m + (j - 0.5) * 0.33
                a.plot([v.lo, v.hi], [b, b], lw=1.3, c=col)
                a.plot(v.beta, b, "o", ms=4.5, mec=col, mfc=col if v.q < 0.05 else "white")
        a.set(
            ylim=(3.56, -0.55),
            yticks=range(4),
            yticklabels=["Gut", "PsO 28", "PsO 14", "Lung"] if not i else [""] * 4,
            xlabel="Δ log expression",
        )
        a.xaxis.set_major_locator(MaxNLocator(nbins=4))
        axis(a)
        top(a, ["Epi", "Myeloid"], cols[:2])
    b = (
        tab("bulk")
        .query('time=="Change" and arm=="Active"')
        .merge(
            tab("fixed")
            .query('analysis=="Common"')[["study", "difference"]]
            .rename(columns={"difference": "matched"}),
            on="study",
        )
    )
    for j, k in enumerate(["Skin", "Gut", "Joint"]):
        a = p.panel(
            "GHI"[j],
            (j * 61, 123, 61, 58),
            {"Skin": "Skin", "Gut": "Intestine", "Joint": "Synovium"}[k],
            (14, 14, 4, 14),
        )
        v = b[b.tissue == k]
        for r in v.itertuples():
            a.plot([0, 1], [r.difference, r.matched], "-o", lw=0.9, color=pop[k], ms=3.5)
        a.axhline(0, lw=0.6, ls=":", c="k")
        a.set(
            xticks=[0, 1],
            xticklabels=["Available", "Shared"],
            ylim=(-1, 1),
            yticks=[-1, 0, 1],
            xlim=(-0.33, 1.33),
            ylabel="Difference in ρ",
        )
        note(a, f"{len(v)} studies, n = {v.people.sum()}")
    a = p.panel("J", (0, 181, 101, 61), "Changes in resolving gut sites", (35, 15, 7, 13))
    d = (
        tab("paired")
        .query('context=="IBD IN" and lineage=="All" and family=="85 programs" and q<0.05')
        .sort_values("beta")
    )
    a.axvline(0, lw=0.7, c="k", ls=":")
    for i, r in enumerate(d.itertuples()):
        a.plot([r.lo, r.hi], [i, i], color=BLUE if r.beta < 0 else RED)
        a.plot(r.beta, i, "o", mfc=BLUE if r.beta < 0 else RED, mec="white", mew=0.3, ms=6)
    a.set(
        yticks=range(len(d)),
        yticklabels=d.program,
        ylim=(len(d) - 0.5, -0.5),
        xlabel="Change in CP10k",
    )
    axis(a)
    note(a, "31 sites, 16 people")
    a = p.panel("K", (101, 181, 82, 61), "Skin versus synovium", (26, 14, 6, 12))
    u = tab("permutation").query('first=="Skin" and second=="Joint"')
    d = tab("fixed")
    labs = ["Shared", "Excl. S100", "A8 only", "A9 only"]
    for j, r in enumerate(u.itertuples()):
        a.plot([r.mean1, r.mean2], [j] * 2, color="#94A3AB")
        for val, col in [(r.mean1, PURPLE), (r.mean2, TEAL)]:
            a.plot(val, j, "o", c=col, ms=5)
        a.text(0, j - 0.15, "%.3f" % r.q, ha="center", va="bottom")
    a.set(
        yticks=range(4),
        yticklabels=labs,
        xticks=[-0.5, 0, 0.5],
        xlim=(-0.55, 0.55),
        ylim=(3.55, -0.75),
        xlabel="Difference in ρ",
    )
    axis(a)
    top(a, ["Skin", "Joint"], [PURPLE, TEAL])
    save(p)


if __name__ == "__main__":
    plot()
