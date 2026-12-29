"""Integrated maps from the frozen, named reference atlas cell and nucleus grids."""

from pathlib import Path
import math
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from matplotlib import patheffects as pe
from matplotlib.textpath import TextToPath
from matplotlib.font_manager import FontProperties
from scipy.ndimage import gaussian_filter
from himofig import ROOT, Page, LINE

here = Path(__file__).resolve().parent
repo = ROOT / "reference_atlas/report"
tags = {
    "T": "T cells",
    "MonoMac": "Monocytes and macrophages",
    "B": "B cells",
    "NK": "NK cells",
    "Epithelial": "Epithelial cells",
    "Endothelial": "Endothelial cells",
    "Fibroblast": "Fibroblasts",
}


def image(d, classes, name, mode):
    d = d.copy()
    x = d.x.values - d.x.min()
    y = d.y.values - d.y.min()
    w = x.max() + 1
    h = y.max() + 1
    z = y * w + x
    n = d.n.to_numpy()
    c = np.array([to_rgb(k) for k in classes.color])
    codes = classes.index.get_indexer(d[name])
    assert codes.min() >= 0
    assert np.array_equal(np.bincount(codes, weights=n), classes[mode].values)

    def bin(v):
        return np.bincount(z, weights=v, minlength=h * w).reshape(h, w)

    den = bin(n)
    N = np.maximum(1, den)
    q = np.quantile(den[den > 0], 0.975)
    alpha = np.where(den > 0, 0.16 + 0.84 * np.minimum(1, np.log1p(den / 2) / np.log1p(q / 2)), 0)
    rgb = np.dstack([255 * (1 + alpha * (bin(n * c[codes, j]) / N - 1)) for j in range(3)])
    # Enrichment-weighted anchor within the actual occupied bins.
    b = int(round(max(w, h) * 0.02))
    zz = (x // b) + (y // b) * (1 + w // b)
    pop = np.bincount(zz, weights=n)
    xy = []
    for i in range(len(classes)):
        s = codes == i
        mass = np.bincount(zz[s], weights=n[s], minlength=len(pop))
        j = np.argmax(mass * (0.12 + 0.88 * mass / np.maximum(pop, 1)))
        keep = s & (zz == j)
        xy.append(
            [
                np.average(x[keep], weights=n[keep]) + 0.5,
                h - 0.5 - np.average(y[keep], weights=n[keep]),
            ]
        )
    return np.clip(rgb[::-1], 0, 255).astype("uint8"), np.array(xy)


def frame(a, d, T, key, metric, width, height):
    img, an = image(d, T, key, metric)
    h, w = img.shape[:2]
    if key == "lineage":
        an = np.column_stack([T.x, h - T.y])
    k = min((height - 0.8) / h, (width - 2) / w)
    x = (width - w * k) / 2
    y = (height - h * k) / 2
    a.set(xlim=(0, width), ylim=(height, 0))
    a.set_axis_off()
    a.imshow(
        img, extent=(x, x + w * k, y + h * k, y), interpolation="lanczos", aspect="auto", zorder=0
    )
    return np.array([x, y]) + an * k, img, (x, y, k)


font = FontProperties(family="Arial", size=9)
tt = TextToPath()


def dim(label):
    return max(
        tt.get_text_width_height_descent(t, font, False)[0] for t in label.split("\n")
    ) * 25.4 / 72, 3.21 * (label.count("\n") + 1)


def stroke(a, x, y, s, label):
    w, h = dim(label)
    # Connect the nearest edge of the printed label to the local mode.
    tx, ty = s
    dx, dy = tx - x, ty - y
    t = max(abs(dx) / (w / 2 + 0.53), abs(dy) / (h / 2 + 0.18))
    if t > 1 and (np.hypot(dx, dy) * (1 - 1 / t) > 0.65):
        x0 = x + dx / t
        y0 = y + dy / t
        a.plot(
            [tx, x0],
            [ty, y0],
            lw=0.48,
            c="#202833",
            zorder=2,
            path_effects=[pe.withStroke(linewidth=1.05, foreground="white", alpha=0.8)],
        )
        a.plot([tx], [ty], ".", ms=2.2, c="#202833", zorder=3)
    # Separate white halo keeps searchable black text as embedded Arial.
    a.text(
        x,
        y,
        label,
        size=9,
        ha="center",
        va="center",
        linespacing=1.00,
        zorder=4,
        c="white",
        path_effects=[pe.withStroke(linewidth=1.35, foreground="white")],
    )
    a.text(x, y, label, size=9, ha="center", va="center", linespacing=1.00, zorder=5)


def draw_map(p, box):
    a = p.panel("C", box, "Integrated atlas (23,031,807 profiles)", pad=(0, 6, 0, 0))
    W = box[2]
    H = box[3] - 6
    T = pd.read_table(repo / "Atlas_global_lineages.tsv").set_index("lineage")
    d = pd.read_table(repo / "global.tsv.gz", usecols=["x", "y", "lineage", "n"])
    assert len(T) == 33 and d.n.sum() == 23031807 and T.color.to_dict() == LINE
    an, _, _ = frame(a, d, T, "lineage", "profiles", W, H)
    names = {
        "NK": "NK cells",
        "Plasma": "Plasma cells",
        "ILC": "ILCs",
        "DC": "DCs",
        "HSPC": "HSPCs",
        "Platelet": "Platelets / MKs",
        "OPC": "OPCs",
        "Glia": "Other glia",
        "MonoMac": "Monocytes and\nmacrophages",
    }
    # Physical label coordinates for a 116 x 89 mm panel.
    loc = {
        "T": (22, 46),
        "MonoMac": (47.5, 6.4),
        "B": (34, 22.3),
        "NK": (14, 23.4),
        "ILC": (25, 32),
        "HSPC": (33.4, 39.9),
        "Plasma": (38.7, 45.3),
        "Erythroid": (34, 59.3),
        "Epithelial": (55, 68),
        "DC": (44, 17.5),
        "Microglia": (83.5, 6.2),
        "OPC": (100, 11),
        "Platelet": (46, 26.6),
        "Basophil": (39.7, 32.4),
        "Eosinophil": (58.2, 34),
        "Mast": (48, 40.4),
        "Neutrophil": (61.3, 21.5),
        "Oligodendrocyte": (70, 15.4),
        "Hepatocyte": (100, 19.4),
        "Cholangiocyte": (102, 28.5),
        "Astrocyte": (76.8, 28.2),
        "Neuron": (101, 34),
        "Endothelial": (54.6, 50.7),
        "Adipocyte": (72.8, 43.8),
        "Mural": (69.2, 53.7),
        "Chondrocyte": (96.2, 45.8),
        "Mesothelial": (80.1, 37.7),
        "Stellate": (103.3, 40.2),
        "Odontoblast": (97, 57),
        "Fibroblast": (86.6, 52),
        "Melanocyte": (72, 63.2),
        "Glia": (84, 69.5),
        "Cardiomyocyte": (100.7, 75.3),
    }
    for (k, r), s in zip(T.iterrows(), an):
        x, y = loc[k]
        stroke(a, x * W / 116, y * H / 83, s, names.get(k, r.label))
    x, y = 6, H - 6
    for dx, dy in [(11, 0), (0, -11)]:
        a.annotate(
            "",
            xy=(x + dx, y + dy),
            xytext=(x, y),
            arrowprops=dict(
                arrowstyle="-|>", lw=0.8, color="black", shrinkA=0, shrinkB=0, mutation_scale=7
            ),
        )
    a.text(x + 5, y + 2.8, "UMAP 1", ha="center", va="center")
    a.text(x - 2.7, y - 5, "UMAP 2", ha="center", va="center", rotation=90)


def short(t):
    gene, s = t.split("+ ", 1)
    descriptions = {
        "naive-like T cells": "naive-like",
        "memory-like CD4 T cells": "memory CD4",
        "cytotoxic CD8 T cells": "cytotoxic CD8",
        "effector memory-like CD8 T cells": "TEM-like CD8",
        "regulatory CD4 T cells": "Treg",
        "gamma delta T cells": "γδ T",
        "MAIT-like cells": "MAIT-like",
        "interferon-high naive-like T cells": "IFN-high",
        "cytotoxic T cells": "cytotoxic",
        "cycling cytotoxic CD8 T cells": "cycling CD8",
        "regulatory T cells": "Treg",
        "classical monocytes": "classical",
        "alveolar macrophages": "alveolar Mφ",
        "perivascular-like macrophages": "perivascular Mφ",
        "complement-rich macrophages": "complement Mφ",
        "nonclassical monocytes": "nonclassical",
        "interferon-high classical monocytes": "IFN-high mono",
        "inflammatory monocytes": "inflam. mono",
        "cycling alveolar macrophages": "cycling Mφ",
        "goblet cells": "goblet",
        "thick ascending limb cells": "TAL",
        "type 2 alveolar cells": "AT2",
        "keratin-rich reactive epithelial cells": "reactive",
        "intestinal goblet cells": "goblet",
        "spinous keratinocytes": "spinous",
        "absorptive enterocytes": "enterocyte",
        "ciliated cells": "ciliated",
        "proximal tubule cells": "PT",
        "enterochromaffin cells": "EC",
        "endometrial secretory cells": "secretory",
        "interferon-high spinous keratinocytes": "IFN-high",
        "cycling keratin-rich reactive epithelial cells": "cycling",
        "serous acinar cells": "acinar",
        "gastric chief cells": "chief",
        "type 1 alveolar cells": "AT1",
        "sweat gland cells": "sweat gland",
        "tuft cells": "tuft",
        "suprabasal squamous cells": "squamous",
        "naive-like B cells": "naive-like",
        "memory-like B cells": "memory-like",
        "activated B cells": "activated",
        "atypical B cells": "atypical",
        "interferon-high naive-like B cells": "IFN-high",
        "cycling precursor B cells": "cycling",
        "inflammatory fibroblasts": "inflammatory",
        "decidual-like stromal cells": "decidual-like",
        "adventitial-like fibroblasts": "adventitial-like",
        "intestinal niche fibroblasts": "intestinal niche",
        "cycling matrix-rich fibroblasts": "cycling",
        "MHC class II-rich fibroblasts": "MHC II-high",
        "lining-like synovial fibroblasts": "synovial lining",
        "alveolar fibroblasts": "alveolar",
        "myofibroblasts": "myofibroblast",
        "capillary endothelial cells": "capillary",
        "venous endothelial cells": "venous",
        "lymphatic endothelial cells": "lymphatic",
        "brain endothelial cells": "brain",
        "arterial endothelial cells": "arterial",
        "sinusoidal endothelial cells": "sinusoidal",
        "aerocyte capillary cells": "aerocyte",
    }
    return gene + "+\n" + descriptions[s]


def place(anchors, labels, im, t, W, H):
    # Generate candidate label positions and penalize obscured map areas.
    x0, y0, r = t
    den = np.pad(np.cumsum(np.cumsum((1 - im.mean(2) / 255) ** 0.56, 0), 1), ((1, 0), (1, 0)))

    def occ(x, y, w, h):
        i = np.clip(
            np.rint((x + np.array([[-0.5], [0.5]]) * w - x0) / r).astype(int), 0, den.shape[1] - 1
        )
        j = np.clip(
            np.rint((y + np.array([[-0.5], [0.5]]) * h - y0) / r).astype(int), 0, den.shape[0] - 1
        )
        return (
            (den[j[0], i[0]] + den[j[1], i[1]] - den[j[0], i[1]] - den[j[1], i[0]])
            * r
            * r
            / (w * h)
        )

    dims = np.array([dim(v) for v in labels]) + [2.45, 1.12]
    opt = []
    N = len(labels)
    av = anchors
    for i, ((ax, ay), (w, h)) in enumerate(zip(av, dims)):
        dist = np.arange(1.0, 40.0, 0.95)[:, None]
        t = np.arange(0, 2 * np.pi, 0.125)
        x = (ax + np.cos(t) * (dist + w * 0.52)).ravel()
        y = (ay + np.sin(t) * (dist + h * 0.52)).ravel()
        ok = (x > w / 2 + 0.8) & (y > h / 2 + 0.3) & (x < W - w / 2 - 0.8) & (y < H - h / 2 - 0.45)
        x = x[ok]
        y = y[ok]
        u = x - ax
        v = y - ay
        f = 1 / np.maximum(abs(u) / (w / 2), abs(v) / (h / 2))
        lx = x - u * f
        ly = y - v * f
        d = np.hypot(lx - ax, ly - ay)
        cnt = (
            (abs(x[:, None] - av[:, 0]) < w / 2 + 0.7) & (abs(y[:, None] - av[:, 1]) < h / 2 + 0.7)
        ).sum(1)
        base = 19 * occ(x, y, w, h) + d * 0.5 + np.hypot(u, v) * 0.08 + cnt * 150
        a = np.argsort(base)[:850]
        opt.append(np.array([x[a], y[a], lx[a], ly[a], base[a]]))
    # Repeated coordinate descent on label positions with intersection constraints.
    rng = np.random.default_rng(980)
    best = 1e10
    state = None
    for rep in range(5):
        current = np.zeros((N, 5))
        used = np.zeros(N, dtype=bool)
        for it in range(4):
            for i in rng.permutation(N):
                used[i] = False
                x, y, lx, ly, cost = opt[i]
                cost = cost.copy()
                w, h = dims[i]
                tx, ty = av[i]
                if used.any():
                    X, Y, LX, LY, _ = current[used].T
                    W2, H2 = dims[used].T
                    TX, TY = av[used].T
                    # Rectangle vs rectangle.
                    cost += 1e4 * np.sum(
                        (abs(x[:, None] - X) < (w + W2) * 0.5)
                        & (abs(y[:, None] - Y) < (h + H2) * 0.5),
                        axis=1,
                    )

                    # Segment vs rectangle using midpoint distances to the separating axes.
                    def hit(ax, ay, bx, by, cx, cy, ww, hh):
                        u = ax + bx - 2 * cx
                        v = ay + by - 2 * cy
                        s = abs(ax - bx)
                        t = abs(ay - by)
                        return (
                            (abs(u) < ww + s)
                            & (abs(v) < hh + t)
                            & (abs(u * (ay - by) - v * (ax - bx)) < ww * t + hh * s)
                        )

                    cost += 250 * hit(tx, ty, lx[:, None], ly[:, None], X, Y, W2, H2).sum(1)
                    cost += 250 * hit(TX, TY, LX, LY, x[:, None], y[:, None], w, h).sum(1)

                    def cross(ax, ay, bx, by, x0, y0, x1, y1):
                        return ((bx - ax) * (y0 - ay) - (by - ay) * (x0 - ax)) * (
                            (bx - ax) * (y1 - ay) - (by - ay) * (x1 - ax)
                        ) < 0

                    cost += 55 * (
                        cross(tx, ty, lx[:, None], ly[:, None], TX, TY, LX, LY)
                        & cross(TX, TY, LX, LY, tx, ty, lx[:, None], ly[:, None])
                    ).sum(1)
                j = cost.argmin()
                current[i] = [*opt[i][:4, j], cost[j]]
                used[i] = True
        score = current[:, 4].sum()
        if score < best:
            best = score
            state = current.copy()
    print("Layout", N, round(best, 2), np.round(state[:, 4].max(), 2), flush=True)
    return state[:, :2]


def build_s1():
    p = Page("S1", 246)
    W = 91.5
    H = 82
    d = pd.read_table(repo / "within.tsv.gz", usecols=["x", "y", "cluster", "lineage", "n"])
    assert d.n.sum() == 23031807
    key = pd.read_table(repo / "Atlas_subtypes_named_key.tsv").set_index("cluster")
    paneldata = []
    names = []
    for i, k in enumerate(["T", "MonoMac", "B", "Epithelial", "Fibroblast", "Endothelial"]):
        letter = "ABCDEF"[i]
        R = d[d.lineage == k]
        T = key[key.lineage == k]
        n = R.n.sum()
        a = p.panel(
            letter, ((i % 2) * W, (i // 2) * H, W, H), tags[k] + f" ({n:,})", pad=(0, 6, 0, 0)
        )
        anchors, im, t = frame(a, R, T, "cluster", "count", W, H - 6)
        labels = [short(u) for u in T.name]
        positions = place(anchors, labels, im, t, W, H - 6)
        for (keyid, row), (x, y), s, label in zip(T.iterrows(), positions, anchors, labels):
            stroke(a, x, y, s, label)
            names.append(
                [
                    letter,
                    k,
                    keyid,
                    row["name"],
                    label.replace("\n", " "),
                    row.color,
                    row["count"],
                    *s,
                    x,
                    y,
                ]
            )
        desc = f"Within-lineage UMAP of {n:,} {tags[k].lower()} profiles. All {len(T)} named clusters are shown. Each label gives a representative marker and subtype. Repeated names denote distinct clusters with the same annotation. The accompanying map key lists full names, cluster identifiers and counts."
        paneldata.append(["S1", "S1" + letter, "overview/cellmap_subtypes.tsv", desc])
    paneldata.insert(
        0,
        [
            "F1",
            "F1C",
            "../reference_atlas/report/Atlas_global_lineages.tsv",
            "Integrated UMAP of all 23,031,807 named profiles in 33 lineages. Colours at shared grid positions are weighted by profile counts. Leader lines identify local concentrations. Plasma cells include plasmablasts. MKs, megakaryocytes. HSPCs, haematopoietic stem and progenitor cells. OPCs, oligodendrocyte precursor cells. ILCs, innate lymphoid cells.",
        ],
    )
    pd.DataFrame(paneldata, columns=["figure", "panel", "data", "legend"]).to_csv(
        here / "cellmap_panels.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        names,
        columns="panel lineage cluster annotation label color profiles anchor_x_mm anchor_y_mm text_x_mm text_y_mm".split(),
    ).to_csv(here / "cellmap_subtypes.tsv", sep="\t", index=False, float_format="%.4f")
    p.save()


if __name__ == "__main__":
    build_s1()
