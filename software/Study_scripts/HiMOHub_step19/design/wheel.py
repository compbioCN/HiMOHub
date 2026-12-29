from fig import *
from matplotlib.patches import Wedge


def wheel(key="wheel", final=True):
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
            "MonoMac",
            "Plasma",
            "DC",
            "Melanocyte",
            "Erythroid",
            "HSPC",
            "Stellate",
            "Basophil",
            "Platelet",
            "Odontoblast",
            "Mast",
            "Eosinophil",
            "ILC",
            "Neutrophil",
            "B",
            "NK",
            "T",
        ],
        [
            "Epithelial",
            "Mural",
            "OPC",
            "Oligodendrocyte",
            "Glia",
            "Adipocyte",
            "Microglia",
            "Mesothelial",
            "Chondrocyte",
            "Cardiomyocyte",
            "Hepatocyte",
            "Cholangiocyte",
            "Astrocyte",
            "Endothelial",
            "Neuron",
            "Fibroblast",
        ],
    ]
    rows = []
    assert set(labels[0] + labels[1]) == set(c.index) and len(labels[0] + labels[1]) == 33
    for i, L in enumerate(labels):
        assert c.loc[L].named_clusters.sum() == 129
        step = 180 / 129
        left = i == 0
        theta = 270 if left else -90
        direction = -1 if left else 1
        for j, lin in enumerate(L):
            o = c.loc[lin]
            s = step * o.named_clusters
            t1 = theta
            t2 = theta + direction * s
            phi = (t1 + t2) / 2
            theta = t2
            t1, t2 = min(t1, t2) + 0.26, max(t1, t2) - 0.26
            alp = math.radians(phi)
            u = 9.8
            v = 21.5
            top = u + (v - u) * (1 - o.nuclear_share)
            arc(t1, t2, u, top, TEAL)
            arc(t1, t2, top, v, PURPLE)
            q = s / o.named_clusters
            for j0, r in enumerate(k[k.lineage == lin].sort_values("class_order").itertuples()):
                color = (
                    TEAL if r.nuclear_share < 0.10 else PURPLE if r.nuclear_share > 0.90 else GOLD
                )
                rows.append(
                    [
                        lin,
                        r.cluster,
                        (t1 - 0.26 + q * (j0 + 0.5) + 90) % 360,
                        s,
                        "Cell" if color == TEAL else "Nucleus" if color == PURPLE else "Mixed",
                        r.cell,
                        r.nucleus,
                        r.profiles,
                    ]
                )
                arc(t1 - 0.26 + q * (j0 + 0.1), t1 - 0.26 + q * (j0 + 0.9), 22.2, 24.3, color)
            xx = x + math.cos(alp) * 24.6
            yy = y + math.sin(alp) * 24.6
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
            xp = x + direction * (26.65 - 3.9 * ((yl - y) / 24.9) ** 2)
            a.plot([xx, xp], [yy, yl], c="#5D86A0", lw=0.44)
            label = f"{short[lin]} {val}"
            txt(a, xp + direction * 0.75, yl, label, ha="right" if left else "left")
    q = pd.DataFrame(
        rows,
        columns=[
            "lineage",
            "cluster",
            "degrees_clockwise_from_top",
            "class_angle",
            "composition",
            "cells",
            "nuclei",
            "profiles",
        ],
    ).sort_values("degrees_clockwise_from_top")
    assert q.composition.value_counts().to_dict() == dict(Cell=167, Nucleus=76, Mixed=15)
    assert np.allclose(np.diff(q.degrees_clockwise_from_top), 360 / 258)
    q.to_csv(U / "wheel.tsv", sep="\t", index=False, float_format="%.6f")
    cut = 360 * c.cell.sum() / c.profiles.sum() - 90
    arc(-90, cut, 7.89, 9.2, TEAL)
    arc(cut, 270, 7.89, 9.2, PURPLE)
    txt(a, x, y - 2.6, "33", True, "center", size=12)
    txt(a, x, y + 1.94, "classes", True, "center")
    f.savefig(D / (key + ".png"), dpi=246)
    f.savefig(D / (key + ".pdf"))
    if final:
        export(f, "B")
    else:
        plt.close(f)


if __name__ == "__main__":
    wheel()
    E()
    assemble()
