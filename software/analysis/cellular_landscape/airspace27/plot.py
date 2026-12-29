from common import *
from himofig import Page, BLUE, RED, TEAL, PURPLE, GOLD, PAL, plt, mpl
import qa_pdf

P = Page("S78", 239)


def qval(x):
    return "<0.001" if x < 0.001 else f"{x:.3f}"


def qs(x):
    return "q < 0.001" if x < 0.001 else f"q = {x:.3f}"


u = read("cells")


def rank():
    v = dict(pd.read_pickle(Q / "cells.pkl")[-1])
    t = u.query('state=="Resolved" and visit=="Change"').set_index(["center", "partner"])
    for j, (partner, title, name, color, lab) in enumerate(
        [
            ("CA4 | Adhesion", "CA4+ endothelium", "Defense", BLUE, "Adhesion change"),
            ("IgG", "IgG plasma cells", "Defense", PURPLE, "IgG change (pp)"),
            ("WNT2B Fib", "WNT2B+ fibroblasts", "Gland", TEAL, "WNT2B change (pp)"),
        ]
    ):
        ax = P.panel("ABC"[j], (j * 61, 0, 61, 55), title, (15, 14, 4, 13))
        c = "Epithelial " + name
        w = v["Resolved", "Change", c, partner]
        s = t.loc[c, partner]
        x = w[partner]
        y = w[c]
        ax.scatter(x, y, c=color, s=18, lw=0.38, ec="white", zorder=3)
        ax.axhline(0, color="#B4C8D6", lw=0.65)
        ax.axvline(0, color="#B4C8D6", lw=0.65)
        ax.text(0.43, 1.075, f"ρ = {s.rho:.2f}   " + qs(s.q), transform=ax.transAxes, ha="center")
        ax.set(
            xlabel=lab, ylabel=name + " change", ylim=((-3.45, 0.92) if j < 2 else (-1.91, 0.77))
        )
        ax.margins(x=0.10)


def heat():
    cmap = mpl.colors.LinearSegmentedColormap.from_list("br", [BLUE, "#FBFBFB", RED])
    t = u.query('state=="Resolved"')
    for i in range(2):
        if i == 0:
            partner = [
                "CA4 | Adhesion",
                "Venous | Adhesion",
                "IgG",
                "Plasma",
                "IL1B",
                "C1Q",
                "Myeloid",
                "T cells",
                "WNT2B Fib",
                "MHC-II Fib",
                "IL6 Fib",
                "ACTA2 Fib",
                "Fibroblast",
            ]
            names = [
                "CA4+ EC",
                "Vein EC",
                "IgG+ PC",
                "Plasma",
                "IL1B+",
                "C1Q+",
                "Myeloid",
                "T cells",
                "WNT2B+",
                "MHC-II+",
                "IL6+",
                "ACTA2+",
                "Fib",
            ]
            d = t[t.center.isin(["Epithelial Defense", "Epithelial Gland"])]
            cols = ["Epithelial Defense", "Epithelial Gland"]
        else:
            partner = [
                "Adhesion",
                "IL1B",
                "HLA-DRA",
                "IgG",
                "Plasma",
                "Myeloid",
                "WNT2B",
                "CA4",
                "Endothelium",
                "T cells",
                "Activated stroma",
                "Fibroblast",
            ]
            names = [
                "Adhesion",
                "IL1B",
                "HLA-DRA",
                "IGHG1",
                "Plasma",
                "Myeloid",
                "WNT2B",
                "CA4",
                "Vascular",
                "T cells",
                "Act. Fib",
                "Fib",
            ]
            d = read("validation").query('study=="Pooled" and state=="Resolved"')
            cols = ["Defense", "Gland"]
        a = P.panel(
            "DE"[i], (i * 58, 55, 58, 80), ["Gut cell programs", "Bulk gut RNA"][i], (19, 17, 4, 12)
        )
        temp = d.set_index(["partner", "visit", "center"])
        vals = temp.reindex(pd.MultiIndex.from_product([partner, ["Change", "Follow-up"], cols]))
        y = vals.rho.values.reshape(-1, 4)
        assert np.isfinite(y).all()
        im = a.imshow(y, vmin=-1, vmax=1, cmap=cmap, aspect="auto", interpolation="nearest")
        ii, jj = np.where(vals.q.values.reshape(-1, 4) < 0.05)
        a.scatter(jj, ii, s=5, c="black")
        a.axvline(1.5, color="white", lw=1.5)
        a.set(
            xticks=range(4),
            xticklabels=["Def", "Gld", "Def", "Gld"],
            yticks=range(len(partner)),
            yticklabels=names,
        )
        a.tick_params(top=True, labeltop=True, bottom=False, labelbottom=False, length=0, pad=1.5)
        for j, s in enumerate(["Change", "Post"]):
            a.text(0.25 + 0.5 * j, 1.095, s, ha="center", va="bottom", transform=a.transAxes)
        for x in a.spines.values():
            x.set_visible(False)
        c = P.sub((i * 58 + 21, 125, 29, 2.0))
        bar = P.fig.colorbar(im, cax=c, orientation="horizontal", ticks=[-1, 0, 1])
        c.tick_params(length=1.5, pad=1)
        a.text(-0.34, -0.104, "ρ", transform=a.transAxes)
    v = (
        read("contrast")
        .query('study=="GSE100833 and GSE112366" and visit=="Change" and first=="Defense"')
        .set_index("partner")
    )
    a = P.panel("F", (116, 55, 67, 80), "Defense minus gland", (21, 17, 12, 12))
    a.axvline(0, lw=0.7, color="#9EB3C6")
    for j, name in enumerate(partner):
        r = v.loc[name]
        col = RED if r.q < 0.05 else BLUE
        a.errorbar(
            r.beta,
            j,
            xerr=[[r.beta - r.lo], [r.hi - r.beta]],
            fmt="o",
            c=col,
            ms=3.8,
            mfc=col if r.q < 0.05 else "white",
            capsize=1.4,
        )
        a.text(1.005, j, qval(r.q), ha="left", va="center", transform=a.get_yaxis_transform())
    a.text(1.11, 1.035, "q", transform=a.transAxes, ha="center")
    a.text(0.43, 1.065, "35 people, 44 sites", transform=a.transAxes, ha="center")
    a.set(
        yticks=range(len(names)),
        yticklabels=names,
        ylim=(len(names) - 0.5, -0.5),
        xlim=(-0.91, 1.08),
        xlabel="Difference in ρ",
        xticks=[-0.5, 0, 0.5, 1],
    )
    a.tick_params(axis="y", length=0, pad=1.5)


def skin():
    x = pd.read_pickle(Q / "skin_pairs.pkl").query(
        'center=="Defense" and partner=="Interferon" and model=="Basic"'
    )
    d = x[x.group == "paired"].sort_values("Outer")
    assert len(d) == 21
    z = d.iloc[10]
    sections = [
        (m, v, xy)
        for m, v, xy in pd.read_pickle(Q / "maps.pkl")
        if m["donor"] == z.donor and m["group"] == "lesion"
    ]
    m, v, xy = max(sections, key=lambda t: len(t[1]))
    for j, (label, c) in enumerate([("Defense", RED), ("Interferon", PURPLE)]):
        a = P.panel("GH"[j], (j * 54, 135, 54, 51), "Skin " + label.lower(), (1, 7, 1, 10))
        a.axis("off")
        a.set_aspect("equal")
        cmap = mpl.colors.LinearSegmentedColormap.from_list("whitecolor", ["#E6EFF6", c])
        h = a.scatter(
            *xy.T, s=8.8, marker="h", linewidths=0, c=v[label], vmin=0, vmax=[4, 1][j], cmap=cmap
        )
        a.margins(0.02)
        a.invert_yaxis()
        b = P.sub((j * 54 + 10, 177, 34, 1.8))
        P.fig.colorbar(
            h, cax=b, orientation="horizontal", ticks=[0, 2, 4] if j == 0 else [0, 0.5, 1]
        )
        b.tick_params(length=1.2, pad=1)
    a = P.panel("I", (108, 135, 75, 51), "Defense and interferon", (16, 9, 5, 9))
    a.axhline(0, color="#AFC2D1", lw=0.7)
    t = x[x.group != "paired"].pivot(index=["study", "donor"], columns="group", values="Outer")
    for j, (study, w) in enumerate(t.groupby(level="study")):
        co = [BLUE, RED][j]
        lines = w[["reference", "lesion"]].values.T
        a.plot([0, 1], lines, c=co, lw=0.65, alpha=0.65, marker="o", ms=2.6)
        a.text(0.32, 0.765 - j * 0.115, "GSE" + study[3:], transform=a.transAxes, ha="center")
        a.scatter([0.087], [0.79 - j * 0.115], c=co, transform=a.transAxes, s=12)
    q = (
        read("skin")
        .query(
            'study=="All" and group=="paired" and center=="Defense" and partner=="Interferon" and model=="Basic" and band=="Outer"'
        )
        .q.iat[0]
    )
    a.text(0.32, 0.905, qs(q), ha="center", transform=a.transAxes)
    a.set(
        xticks=[0, 1],
        xticklabels=["Nonlesional", "Lesional"],
        xlim=(-0.25, 1.28),
        ylim=(-0.22, 0.82),
        ylabel="Spatial association (z)",
    )


def bulk():
    x = read("tissue").query(
        'tissue=="Skin" and study=="All" and arm=="Active" and visit=="Follow-up" and model=="Basic"'
    )
    for j, key in enumerate(["Defense", "Other defense"]):
        a = P.panel(
            "JK"[j],
            (91.5 * j, 186, 91.5, 53),
            ["Treated skin, seven genes", "Excluding S100A8 and S100A9"][j],
            (22, 10, 15, 12),
        )
        a.axvline(0, lw=0.7, c="#AFC2D1")
        names = [
            "Interferon",
            "CXCL9/10",
            "T cells",
            "IL1B",
            "Endothelium",
            "Capillary",
            "Fibroblast",
        ]
        v = x[x.center == key].set_index("partner")
        for i, k in enumerate(names):
            r = v.loc[k]
            col = PURPLE if r.beta > 0 else TEAL
            a.errorbar(
                r.beta,
                i,
                xerr=[[r.beta - r.lo], [r.hi - r.beta]],
                fmt="o",
                c=col,
                mfc=col if r.q < 0.05 else "white",
                ms=4.3,
                capsize=2,
            )
            a.text(1.03, i, qval(r.q), va="center", transform=a.get_yaxis_transform())
        a.text(1.09, 1.03, "q", ha="center", transform=a.transAxes)
        a.set(
            xlabel="Standardized slope",
            yticks=range(len(names)),
            yticklabels=names,
            xlim=(-0.75, 0.82),
            ylim=(len(names) - 0.5, -0.5),
        )
        a.tick_params(axis="y", length=0)


if __name__ == "__main__":
    rank()
    heat()
    skin()
    bulk()
    P.save()
    flags, docs, images = qa_pdf.audit("S78", P.dir.parent)
    (Q / "layout.txt").write_text(str(docs) + "\n" + str(flags) + "\n" + str(images))
    print(flags[:20])
    assert not flags
