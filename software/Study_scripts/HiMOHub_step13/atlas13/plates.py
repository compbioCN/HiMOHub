from himofig import *
from namebook import df as labels
import pymupdf as pdf
from matplotlib.colors import LinearSegmentedColormap
import multiprocessing as mp
from string import ascii_uppercase

P = HERE / "atlas13"
d = pd.read_table(P / "genes.tsv")
v = pd.read_table(P / "localization.tsv", index_col=0)
n = pd.read_table(P / "localization_n.tsv", index_col=0)
classes = "T B Plasma NK ILC MonoMac DC Mast Neutrophil Basophil Eosinophil HSPC Platelet Erythroid Endothelial Fibroblast Mural Stellate Chondrocyte Adipocyte Epithelial Hepatocyte Cholangiocyte Mesothelial Melanocyte Odontoblast Cardiomyocyte Neuron OPC Oligodendrocyte Astrocyte Microglia Glia".split()
ab = "T B Plasma NK ILC MNP DC Mast Neut Baso Eosin HSPC Plt Ery Endo Fib Mural Stell Chond Adipo Epi Hep Chol Meso Mel Odont Card Neur OPC Oligo Astro MG Glia".split()
assert len(classes) == len(ab) == 33
v = v.loc[classes]
n = n.loc[classes]
x = labels.copy()
x["sources"] = x.signature.map(d.groupby("signature").sources.max())
order = [
    "PF004",
    "PF011",
    "PF016",
    "PF014",
    "PF001",
    "PF006",
    "PF009",
    "PF048",
    "PF019",
    "PF030",
    "PF003",
    "PF025",
    "PF007",
    "PF026",
    "PF043",
]
t = x.set_index("signature")
order += (
    t.drop(order)
    .sort_values(["theme", "sources", "name"], ascending=[True, False, True])
    .index.tolist()
)
cmap = LinearSegmentedColormap.from_list(
    "Z", ["#2A5E8B", "#70BACA", "#FAF9F4", "#F7B57E", "#B62732"]
)
cmap.set_bad("#D8DEE5")


def page(j):
    p = Page("P" + str(j + 1), 246)
    for i, f in enumerate(order[j * 5 : (j + 1) * 5]):
        y = 49.2 * i
        s = t.loc[f]
        b = d[d.signature == f].head(6)
        a = p.panel(ascii_uppercase[i], (0, y, 183, 49.2), s["name"], (27, 9.6, 130, 12.7))
        a.barh(
            range(6),
            b.votes,
            color=PAL[(i + 2 * j + 7) % len(PAL)]
            if (i + 2 * j + 7) % len(PAL) not in (2, 10, 9)
            else TEAL,
            height=0.65,
            linewidth=0,
        )
        a.set(
            xlim=(0, s.sources * 1.3),
            ylim=(5.5, -0.5),
            xticks=[],
            yticks=range(6),
            yticklabels=b.gene,
        )
        for kk, num in enumerate(b.votes):
            a.text(num + 0.035 * s.sources, kk, str(num), va="center")
        a.tick_params(length=0, pad=2)
        for sp in a.spines.values():
            sp.set_visible(False)
        a.text(0.06, -0.015, "Source votes", transform=a.transAxes, va="top")
        a.text(0.06, -0.16, "of " + str(s.sources), transform=a.transAxes, va="top")
        h = p.sub((54, y + 9.6, 128, 26.9))
        z = v[b.gene].where(n[b.gene] >= 2).T.to_numpy()
        h.pcolormesh(
            np.arange(34), np.arange(7), z, vmin=-2, vmax=2, cmap=cmap, lw=0.25, edgecolors="white"
        )
        h.set(ylim=(6, 0), xticks=np.arange(33) + 0.5, yticks=[])
        h.set_xticklabels(ab, rotation=70, ha="right", rotation_mode="anchor")
        h.tick_params(length=0, pad=1.5)
        for sp in h.spines.values():
            sp.set_visible(False)
        for k, cl in enumerate(classes):
            h.add_patch(
                mpl.patches.Rectangle(
                    (k + 0.03, -0.53), 0.94, 0.405, fc=LINE[cl], lw=0, clip_on=False
                )
            )
        h.text(0.49, 1.215, "Mean expression z", transform=h.transAxes, va="center")
        c = p.sub((148, y + 2, 28, 1.8))
        bar = p.fig.colorbar(
            mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-2, 2), cmap=cmap),
            cax=c,
            orientation="horizontal",
            ticks=[-2, 0, 2],
        )
        bar.outline.set_visible(False)
        c.tick_params(length=0, pad=0.55)
    p.save()


def book():
    idx = x.set_index("signature").loc[order].reset_index()
    idx["plate"] = ["P%d%s" % (1 + i // 5, ascii_uppercase[i % 5]) for i in range(85)]
    idx.to_csv(P / "plate_index.tsv", sep="\t", index=False)
    pd.DataFrame({"class": classes, "axis": ab}).to_csv(P / "key.tsv", sep="\t", index=False)
    out = pdf.open()
    toc = []
    for j in range(1, 18):
        code = f"P{j}"
        with pdf.open(HERE / "output" / code / (code + ".pdf")) as src:
            out.insert_pdf(src)
        toc.append([1, "   /   ".join(t.loc[order[(j - 1) * 5 : j * 5], "short"].values), j])
        for k in range(5):
            panel = code + ascii_uppercase[k]
            g = order[(j - 1) * 5 + k]
            with pdf.open(HERE / "output" / code / "panels" / (panel + ".pdf")) as src:
                txt = src[0].get_text()
                assert all(a in txt for a in t.loc[g].representatives.split("|")), (panel, txt)
                src[0].get_pixmap(matrix=pdf.Matrix(3, 3), alpha=False).save(
                    HERE / "portal/explorer" / ("program_" + panel + ".png")
                )
    out.set_toc(toc)
    out.save(HERE / "release/Program_atlas.pdf", deflate=True, garbage=4)


if __name__ == "__main__":
    (HERE / "release").mkdir(exist_ok=True)
    (HERE / "portal/explorer").mkdir(parents=True, exist_ok=True)
    with mp.get_context("fork").Pool(4) as workers:
        workers.map(page, range(17))
    book()
