from fig import *
from matplotlib.patches import Wedge


def wheel(key="wheel"):
    f, a = panel("B", 109, 59)
    c = read(U / "classes.tsv").set_index("lineage")
    k = read(U / "clusters.tsv")
    for x, s, fill in [
        (8, "18,770,949 cells", TEAL),
        (42, "4,260,858 nuclei", PURPLE),
        (76, "258 clusters", GOLD),
    ]:
        if fill != GOLD:
            ell(a, x + 1.35, 3.24, 2.8, 2.8, fill)
        else:
            for i, cc in enumerate([TEAL, GOLD, PURPLE]):
                block(a, x + i * 0.97, 1.96, 0.8, 2.55, cc)
        txt(a, x + 3.9, 3.28, s, True)
    x = 54.5
    y = 32.05

    def arc(theta1, theta2, inner, outer, fc, z=1):
        if theta2 > theta1:
            a.add_patch(
                Wedge(
                    (x, y), outer, theta1, theta2, width=outer - inner, fc=fc, ec="none", zorder=z
                )
            )

    labels = [
        [
            "Erythroid",
            "Platelet",
            "HSPC",
            "Basophil",
            "Mast",
            "Eosinophil",
            "DC",
            "T",
            "Plasma",
            "ILC",
            "B",
            "NK",
            "MonoMac",
            "Neutrophil",
            "Chondrocyte",
            "Melanocyte",
            "Odontoblast",
        ],
        [
            "Microglia",
            "Glia",
            "OPC",
            "Oligodendrocyte",
            "Astrocyte",
            "Neuron",
            "Epithelial",
            "Fibroblast",
            "Endothelial",
            "Mural",
            "Mesothelial",
            "Stellate",
            "Adipocyte",
            "Cholangiocyte",
            "Hepatocyte",
            "Cardiomyocyte",
        ],
    ]
    for i, L in enumerate(labels):
        print(c.loc[L].named_clusters.sum())
        step = 180 / (len(L) + c.loc[L].named_clusters.sum() / 8)
        left = i == 0
        theta = 270 if left else -90
        direction = -1 if left else 1
        for j, lin in enumerate(L):
            o = c.loc[lin]
            s = step * (1 + o.named_clusters / 8)
            t1 = theta
            t2 = theta + direction * s
            phi = (t1 + t2) / 2
            theta = t2
            t1, t2 = min(t1, t2) + 0.55, max(t1, t2) - 0.55
            alp = math.radians(phi)
            u = 9.8
            v = 21.5
            top = u + (v - u) * (1 - o.nuclear_share)
            arc(t1, t2, u, top, TEAL)
            arc(t1, t2, top, v, PURPLE)
            q = (t2 - t1) / o.named_clusters
            for j0, r in enumerate(k[k.lineage == lin].sort_values("class_order").itertuples()):
                color = (
                    TEAL if r.nuclear_share < 0.10 else PURPLE if r.nuclear_share > 0.90 else GOLD
                )
                arc(t1 + q * j0, t1 + q * (j0 + 0.79), 22.2, 24.3, color)
            xx = x + math.cos(alp) * 24.9
            yy = y + math.sin(alp) * 24.9
            yl = 7.42 + 49.4 * j / (len(L) - 1)
            n = int(o.profiles)
            val = (
                f"{n / 1e6:.2f}M"
                if n >= 1e6
                else f"{n / 1e3:.0f}k"
                if n >= 1e5
                else f"{n / 1e3:.1f}k"
                if n >= 1000
                else str(n)
            )
            xp = x + direction * (26.3 - 4.4 * ((yl - y) / 24.9) ** 2)
            a.plot([xx, xx + (xp - xx) * 0.72, xp], [yy, yl, yl], c="#5D86A0", lw=0.44)
            label = f"{short[lin]} {val}"
            txt(a, xp + direction * 0.75, yl, label, ha="right" if left else "left")
    txt(a, x, y - 2.6, "33", True, "center", size=12)
    txt(a, x, y + 1.94, "classes", True, "center")
    f.savefig(D / (key + ".png"), dpi=246)
    f.savefig(D / (key + ".pdf"))
    plt.close(f)


if __name__ == "__main__":
    wheel()
