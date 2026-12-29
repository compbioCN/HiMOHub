from himofig import *
from matplotlib.patches import Circle, FancyArrowPatch
import pymupdf as pdf
from matplotlib.colors import LinearSegmentedColormap
from display import expand

P = HERE / "atlas13"
A = HERE.parent / "program_families/atlas"
c = pd.read_table(A / "catalog.tsv" if (A / "catalog.tsv").is_file() else A / "catalog.tsv.gz")
f = pd.read_table(P / "families.tsv")
d = pd.read_table(P / "genes.tsv")
r = pd.read_table(P / "votes.tsv")
v = pd.read_table(HERE / "program/pc_disease.tsv")
g = v.query("q<.05")
assert len(g) == 10 and len(v) == 3034
p = Page("P0", 243)
a = p.panel(
    "A",
    (0, 0, 183, 53),
    "From donor profiles to recurrent transcriptional programs",
    (0.5, 7, 0.5, 1),
)
a.set(xlim=(0, 5), ylim=(0, 1))
a.axis("off")
rng = np.random.default_rng(36)
for i, (title, num, col) in enumerate(
    [
        ("Donor profiles", "2,950 donor IDs", BLUE),
        ("Consensus NMF", "980 fits", TEAL),
        ("Stable factors", "5,048 of 5,337", RED),
        ("Source matching", "19,944 edges", PURPLE),
        ("Gene voting", "85 programs", BLUE),
    ]
):
    x = i + 0.5
    a.text(x, 0.91, title, ha="center", weight="bold", va="top")
    a.text(x, 0.044, num, ha="center", va="bottom")
    if i < 4:
        a.add_patch(
            FancyArrowPatch(
                (x + 0.31, 0.48),
                (x + 0.68, 0.48),
                arrowstyle="-|>",
                mutation_scale=10,
                color="#212a35",
                lw=1,
            )
        )
    if i == 0:
        for j in range(3):
            for k in range(3):
                z = x - 0.204 + j * 0.206
                y = 0.25 + k * 0.18
                a.scatter(z, y + 0.073, c=[BLUE, TEAL, RED][k], s=28, lw=0)
                a.add_patch(
                    mpl.patches.Ellipse((z, y), 0.167, 0.071, color=[BLUE, TEAL, RED][k], lw=0)
                )
    if i == 1:
        for j in range(8):
            for k in range(6):
                a.scatter(
                    x - 0.245 + j * 0.07,
                    0.31 + 0.069 * k,
                    s=16,
                    c=[BLUE, RED, TEAL][j // 3],
                    alpha=0.2 + 0.8 * rng.random(),
                    marker="s",
                    lw=0,
                )
    if i == 2:
        for j in range(3):
            for q in range(4):
                xx = np.linspace(-0.24, 0.24, 16)
                yy = (
                    0.245
                    + 0.12 * j
                    + np.exp(-(((xx - 0.11 * (j - 1)) / 0.073) ** 2)) * 0.174
                    + 0.009 * rng.normal(size=len(xx))
                )
                a.plot(xx + x, yy, c=[BLUE, RED, TEAL][j], lw=0.9, alpha=0.82)
    if i == 3:
        for j, (u, b) in enumerate([(-0.15, 0.58), (0.15, 0.56), (0, 0.33)]):
            xy = np.array(
                [
                    [u + x + np.cos(ang) * 0.106, b + np.sin(ang) * 0.088]
                    for ang in np.arange(6) * np.pi / 3
                ]
            )
            for k, z in enumerate(xy):
                for t in xy[:k]:
                    a.plot(*zip(z, t), lw=0.5, c=[TEAL, PURPLE, BLUE][j])
            a.scatter(*xy.T, c=[TEAL, PURPLE, BLUE][j], s=14, lw=0, zorder=4)
        a.plot([x - 0.15, x + 0.15, x, x - 0.15], [0.58, 0.56, 0.33, 0.58], c="black", lw=0.7)
    if i == 4:
        for j, u in enumerate([18, 15, 14, 14, 12, 12]):
            a.barh(
                0.68 - j * 0.079,
                0.57 * u / 18,
                left=x - 0.26,
                height=0.058,
                color=[BLUE, TEAL, RED][j // 2],
            )
a = p.panel("B", (0, 53, 61, 61), "NMF rank", (14, 12, 5, 13))
b = c.drop_duplicates(["p", "cluster"])
x = np.arange(2, 13)
for j, (k, clr) in enumerate([("Class", BLUE), ("Subtype", RED)]):
    vals = b[b.cluster.str.contains("[.]") == bool(j)].k.value_counts().reindex(x, fill_value=0)
    a.bar(x + 0.4 * (j - 0.5), vals, width=0.39, color=clr, label=k)
a.set(xticks=x[::2], xlabel="Selected rank", ylabel="Fits")
a.legend(loc="upper right", handlelength=0.8, bbox_to_anchor=(1.15, 1.08))
a = p.panel("C", (61, 53, 60, 61), "Factor stability", (14, 12, 4, 13))
for key, col in [("cell", BLUE), ("nucleus", RED)]:
    a.hist(
        c.loc[c.modality == key, "stability"],
        bins=np.linspace(0, 1, 26),
        histtype="step",
        lw=1.5,
        color=col,
        label=key.capitalize(),
    )
a.axvline(0.8, lw=0.75, c="black", ls="--")
a.set(xlim=(0, 1), xticks=[0, 0.5, 1], xlabel="Mean cosine", ylabel="Factors")
a.legend(loc="upper left", handlelength=0.8)
a = p.panel("D", (121, 53, 62, 61), "Source support", (13, 12, 4, 13))
m = f.blocks.value_counts().sort_index()
a.bar(m.index, m, color=TEAL, width=1)
a.set(xlabel="Source groups", ylabel="Programs", xticks=[2, 10, 20, 30], xlim=(0, 35))
a.text(0.95, 0.93, "40 programs\n≥3 sources", va="top", ha="right", transform=a.transAxes)
a = p.panel("E", (0, 114, 118, 71), "Interferon response across 26 source groups", (24, 9, 4, 12))
b = d[d.signature == "PF004"].head(10)
z = r[r.signature == "PF004"].pivot(index="gene", columns="source", values="order").loc[b.gene]
z = z[z.count().sort_values(ascending=False).index]
z.to_csv(P / "interferon_votes.tsv", sep="\t")
a.pcolormesh(
    z.notna(),
    cmap=LinearSegmentedColormap.from_list("yes", ["#edf1f5", BLUE]),
    lw=0.45,
    edgecolor="white",
)
a.set(
    ylim=(10, 0), xticks=[], yticks=np.arange(10) + 0.5, yticklabels=b.gene, xlabel="Source groups"
)
a.tick_params(length=0)
for sp in a.spines.values():
    sp.set_visible(False)
a = p.panel("F", (118, 114, 65, 71), "Consensus genes", (16, 9, 5, 12))
a.barh(np.arange(10), b.votes, color=BLUE, height=0.71)
a.set(ylim=(9.5, -0.5), xticks=[0, 5, 10, 15, 20], yticks=[], xlabel="Source votes", xlim=(0, 22))
for j, votes in enumerate(b.votes):
    a.text(votes + 0.4, j, str(votes), va="center")
a = p.panel("G", (0, 185, 95, 58), "Cross-disease testing", (37, 9, 5, 11))
a.barh(np.arange(4), [85, 40, 37, 4], color=[BLUE, TEAL, PURPLE, RED], height=0.59)
a.set(
    ylim=(3.5, -0.5),
    yticks=range(4),
    yticklabels=["All programs", "≥3 sources", "Tested", "Recurrent"],
    xlim=(0, 99),
    xticks=[0, 20, 40, 60, 80],
    xlabel="Programs",
)
for j, t in enumerate([85, 40, 37, 4]):
    a.text(t + 2, j, str(t), va="center")
a = p.panel("H", (95, 185, 88, 58), "Recurrent effects by cell identity", (24, 9, 16, 14))
rows = ["PF004", "PF011", "PF016", "PF014"]
cc = ["B", "T", "MonoMac", "MonoMac.05", "MonoMac.06"]
z = -np.log10(
    v.pivot(index="program", columns="cluster", values="q").reindex(index=rows, columns=cc)
)
mat = a.pcolormesh(
    z.where(z > -np.log10(0.05)),
    vmin=0,
    vmax=6,
    cmap=LinearSegmentedColormap.from_list("q", ["#fff4df", "#e86f56", "#9a153a"]),
    edgecolor="white",
    lw=1,
)
a.set_facecolor("#ebeff3")
a.set(
    ylim=(4, 0),
    yticks=np.arange(4) + 0.5,
    yticklabels=["IFN", "S100", "IL1R2", "C1q / ECM"],
    xticks=np.arange(5) + 0.5,
    xticklabels=["B", "T", "M", "M5", "M6"],
)
a.tick_params(length=0)
a.set_xlabel("Cell identity")
for sp in a.spines.values():
    sp.set_visible(False)
cb = p.sub((169, 198, 3, 27))
p.fig.colorbar(mat, cax=cb, ticks=[0, 3, 6])
cb.set_title("−log q", fontsize=9, weight="normal", pad=7)
cb.tick_params(length=0)
p.save()
