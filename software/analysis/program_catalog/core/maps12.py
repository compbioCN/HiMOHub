from draw import *
import scipy.sparse as sp
from scipy.ndimage import gaussian_filter
from matplotlib import patheffects as pe
from functools import lru_cache
from PIL import Image
from io import BytesIO

e = R / "portal/explorer"
e.mkdir(exist_ok=True)
tab = read(D / "clusters.tsv")
lines = (
    read(R.parent / "reference_atlas/report/Atlas_global_lineages.tsv")
    .set_index("lineage")
    .label.to_dict()
)
names = {
    **lines,
    "MonoMac": "Monocytes / macrophages",
    "Glia": "Other glia",
    "Platelet": "Platelets / megakaryocytes",
    "OPC": "Oligodendrocyte precursors",
    "HSPC": "Blood progenitors",
    "Plasma": "Plasma cells / plasmablasts",
    "ILC": "Innate lymphoid cells",
}


@lru_cache(2)
def load(local):
    return sp.load_npz(D / ("X_umap" + ("_within" if local else "") + ".npz")).tocsr()


def view(k="", sep=6):
    X = load(bool(k))
    A = np.zeros((824 * 824, 4), dtype="f")
    items = []
    a = tab[tab.lineage == k] if k else tab
    for name in a.groupby("cluster" if k else "lineage").n.sum().sort_values(ascending=False).index:
        h = a[a.cluster == name] if k else a[a.lineage == name]
        ids = h.id.values
        col = h.iloc[0].subcolor if k else LINE[name]
        m = X[np.r_[2 * ids, 2 * ids + 1]].sum(axis=0).A1.reshape(824, 824)
        assert m.sum() == h.n.sum()
        A += m.reshape(-1, 1) * np.array([*mpl.colors.to_rgb(col), 1], dtype="f")
        # Most densely sampled point of this subtype or class.
        y, x = np.unravel_index(
            gaussian_filter(m.reshape(206, 4, 206, 4).sum((1, 3)).astype("f"), 1.25).argmax(),
            (206, 206),
        )
        items.append([name, col, (x + 0.5) / 2.06, (y + 0.5) / 2.06, int(m.sum())])
    B = gaussian_filter(A.reshape(824, 824, 4), (0.94, 0.94, 0))
    z = B[:, :, 3:]
    rgb = 1 + (B[:, :, :3] / np.maximum(0.00001, z) - 1) * (1 - np.exp(-z * 1.9)) ** 0.6
    return (255 * np.clip(rgb, 0, 1)).astype("uint8"), items


def points(a, items, spacing=6.8):
    used = []
    for j, (key, col, x, y, n) in enumerate(items):
        dx, dy = x, y
        for r in np.arange(0, 41, 0.55):
            hit = False
            for t in np.arange(0, 6.29, 0.27):
                u, v = x + r * np.cos(t), y + r * np.sin(t)
                if (
                    2.8 < u < 97.2
                    and 2.4 < v < 97.6
                    and all(((u - xx) / 1.17) ** 2 + (v - yy) ** 2 > spacing**2 for xx, yy in used)
                ):
                    dx, dy = u, v
                    hit = True
                    break
            if hit:
                break
        used.append((dx, dy))
        if np.hypot(dx - x, dy - y) > 2:
            a.plot([x, dx], [y, dy], color="#283F52", lw=0.5)
            a.scatter(x, y, s=3, color="black")
        a.text(
            dx,
            dy,
            str(j + 1),
            va="center",
            ha="center",
            size=9,
            weight="bold",
            path_effects=[pe.withStroke(linewidth=2, foreground="white")],
        )


def show(a, im):
    a.imshow(im, extent=(0, 100, 100, 0), interpolation="lanczos", aspect="auto")
    a.axis("off")


def book():
    allrows = []
    with PdfPages(R / "release/Named_cell_atlas.pdf") as pdf:
        for k in [""] + tab.groupby("lineage").n.sum().sort_values(ascending=False).index.tolist():
            im, z = view(k)
            name = k or "all"
            p = Page(name, 239)
            p.fig.text(
                0.04, 0.975, names.get(k, "All cell classes"), va="top", weight="bold", size=13
            )
            p.fig.text(
                0.96, 0.975, f"{sum(t[-1] for t in z):,} profiles", ha="right", va="top", size=11
            )
            a = p.sub((30, 14, 123, 117))
            show(a, im)
            points(a, z, 4.9)
            a = p.sub((6, 135, 171, 100))
            a.set(xlim=(0, 171), ylim=(100, 0))
            a.axis("off")
            for i, (lab, c, x, y, n) in enumerate(z):
                t = names[lab] if not k else tab.set_index("cluster").loc[lab, "name"]
                caption = t if not k else lab.split(".")[-1] + "   " + t
                tx = 85.5 * (i // 17) if not k else 0
                ty = 2 + (i % 17 if not k else i) * (
                    5.6 if not k else min(7, 95 / max(1, len(z) - 1))
                )
                a.text(tx + 4, ty, i + 1, ha="right", va="center", weight="bold")
                a.scatter(tx + 7, ty, s=20, c=c)
                a.text(tx + 10, ty, caption, va="center")
                a.text(tx + (82 if not k else 168), ty, f"{n:,}", ha="right", va="center")
                allrows.append([name, i + 1, lab, t, c, n, x, y])
            pdf.savefig(p.fig, dpi=600)
            p.fig.savefig(e / ("line_" + name + ".png"), dpi=135)
            plt.close(p.fig)
            print(k, flush=True)
    save(
        pd.DataFrame(allrows, columns="map number id label color profiles peak_x peak_y".split()),
        "map_key.tsv",
    )


if __name__ == "__main__":
    book()
