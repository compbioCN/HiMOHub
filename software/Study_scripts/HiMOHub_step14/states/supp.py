from basis import V
from himofig import *
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats as st
from matplotlib.patches import Rectangle


def rd(n):
    return pd.read_table(n + ".tsv")


def qlabel(v):
    return "q < 0.001" if v < 0.001 else "q = %.3f" % v


def tiny(v):
    return "<0.001" if v < 0.001 else "%.3f" % v


def key(a, txt, colors, x=0.5, y=1.02):
    handles = [
        Line2D([0], [0], marker="o", color=c, linestyle="None", markersize=5, label=n)
        for n, c in zip(txt, colors)
    ]
    a.legend(
        handles=handles,
        ncol=len(txt),
        handlelength=0.65,
        columnspacing=1,
        loc="lower center",
        bbox_to_anchor=(x, y),
        borderaxespad=0,
        borderpad=0,
    )


def hybrid(a):
    a.axvline(0, zorder=-1, c="#aab6c1", lw=0.6)
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)


def line(a, x, y, c):
    x = np.array(x)
    y = np.array(y)
    m, b = np.polyfit(x, y, 1)
    t = np.linspace(x.min(), x.max(), 100)
    e = (
        st.t.ppf(0.975, len(x) - 2)
        * (np.sum((y - (m * x + b)) ** 2) / (len(x) - 2)) ** 0.5
        * np.sqrt(1 / len(x) + (t - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2))
    )
    a.scatter(x, y, s=12, ec="white", lw=0.25, c=c, alpha=0.81)
    a.fill_between(t, m * t + b - e, m * t + b + e, color=c, alpha=0.13, linewidth=0)
    a.plot(t, m * t + b, color=c, lw=1.35)


def corrlabel(a, r, q):
    a.text(
        0.5,
        1.045,
        f"r = {r:.2f}, ".replace("-", "−") + qlabel(q),
        ha="center",
        transform=a.transAxes,
    )


def forest(a, x, clrs, labels, lim, xlabel, heading=0.5):
    hybrid(a)
    for j, (_, t) in enumerate(x.iterrows()):
        a.plot([t.lo, t.hi], [j, j], color=clrs[j])
        a.scatter(t.delta, j, c=clrs[j], s=21, zorder=3)
        a.text(1.05, j, tiny(t.q), ha="left", va="center", transform=a.get_yaxis_transform())
    a.set_ylim(len(x) - 0.48, -0.54)
    a.set_yticks(range(len(x)), labels)
    a.set_xlim(*lim)
    a.set_xlabel(xlabel)
    a.text(1.15, 1.035, "q", transform=a.transAxes, ha="center", style="italic")


p = Page("S15", 232)
col = LinearSegmentedColormap.from_list("div", [BLUE, "#ffffff", RED])
dx = ["SLE", "Crohn", "Sepsis", "RA", "JDM"]
labs = ["SLE", "CD", "Sepsis", "RA", "JDM"]
lookup = dict(zip(dx, labs))
d = pd.read_table(V / "donor_scores.tsv")
score = rd("projection_heldout")
a = p.panel("A", (0, 0, 120, 55), "Blood programs in 309 donors", (34, 14, 2, 6))
feat = d.columns[5:13]
order = [0, 1, 6, 7, 2, 3, 4, 5]
s0 = 0
for k, title in zip(dx, labs):
    val = d.query("source==@k").iloc[:, 5:13].values
    w = score.query("source==@k").x.values
    assert len(val) == len(w)
    I = np.argsort(w)
    v = val[I].T[order, :]
    xlen = np.sqrt(len(val))
    a.imshow(
        v,
        extent=[s0, s0 + xlen, 7.5, -0.5],
        origin="upper",
        aspect="auto",
        interpolation="nearest",
        vmin=-2.4,
        vmax=2.4,
        cmap=col,
    )
    a.text(s0 + xlen / 2, -1, title, ha="center", va="bottom")
    a.text(s0 + xlen / 2, 7.95, str(len(val)), ha="center", va="top")
    s0 += xlen + 0.52
a.set(xlim=(0, s0 - 0.52), ylim=(7.5, -0.5))
a.set_xticks([])
a.set_yticks(
    range(8),
    [
        "MNP · IFN",
        "T · IFN",
        "T · Cell cycle",
        "T · Cytotoxicity",
        "MNP · Early",
        "T · Early",
        "MNP · S100",
        "MNP · IL1R2",
    ],
)
a.tick_params(length=0)
a.text(-0.03, 7.95, "Donors", ha="right", va="top", transform=a.get_yaxis_transform())
for u in a.spines.values():
    u.set_visible(False)
for h in [3.5, 5.5]:
    a.axhline(h, lw=0.65, color="white")
bar = p.sub((91, 2.3, 21, 2.45))
bar.imshow(np.linspace(-1, 1, 110)[None, :], cmap=col, aspect="auto")
bar.axis("off")
for x, t in [(-0.05, "z   −2.4"), (1.05, "2.4")]:
    bar.text(x, 0.52, t, ha="right" if x < 0 else "left", va="center", transform=bar.transAxes)
a = p.panel("B", (120, 0, 63, 55), "Held-out blood variance", (16.1, 12, 4, 11))
v = rd("axis_scores")
for i, (name, c) in enumerate(zip(dx, [PURPLE, TEAL, RED, BLUE, GOLD])):
    q = v[v.held_out.eq(name)].sort_values("component")
    a.barh(i, 100 * q.variance_in_test.values[0], height=0.54, color=c)
a.set_ylim(len(dx) - 0.5, -0.5)
a.set_xlim(0, 41)
a.set_yticks(range(len(dx)), labs)
a.set_xlabel("First component (%)")
a.set_xticks([0, 10, 20, 30, 40])
a.text(0.5, 1.04, "IFN and cell cycle", ha="center", transform=a.transAxes)
a = p.panel("C", (0, 55, 74, 58), "Mixture versus continuous model", (24, 13, 4, 11))
q = rd("phenotype_transfer").query("covariance=='full' and contrast=='vs_t'")
hybrid(a)
sets = ["Blood donors", "Blood series", "Local series"]
cs = [BLUE, PURPLE, RED]
for i, name in enumerate(sets):
    for j, k in enumerate([2, 3, 4]):
        v = q[(q.setting == name) & (q.k == k)].iloc[0]
        y = i + (j - 1) * 0.25
        a.plot([v.lo, v.hi], [y, y], lw=0.95, c=cs[j])
        a.scatter(v["mean"], y, s=19, c=cs[j], zorder=2)
key(a, ["K = 2", "K = 3", "K = 4"], cs, 0.35, 1.055)
a.set_yticks(range(3), ["Donors", "Blood bulk", "Local bulk"])
a.set_ylim(2.5, -0.5)
a.set_xlim(-0.201, 0.18)
a.set_xticks([-0.2, -0.1, 0, 0.1])
a.set_xlabel("Held-out Δ log density")
donor = pd.read_table(V / "paired_donors.tsv")
out = pd.read_table(V / "outcomes.tsv")
for k, x, dx, c in [("D", 74, "Crohn", TEAL), ("E", 129, "Sepsis", RED)]:
    b = donor.query("source==@dx and target=='B · IFN response'")
    r = out.query("source==@dx and target=='B · IFN response' and axis=='PC1'").iloc[0]
    a = p.panel(
        k, (x, 55, 55 if x == 74 else 54, 58), lookup[dx] + f"  (n = {len(b)})", (13, 12, 3, 11)
    )
    z = lambda a: (a - a.mean()) / a.std()
    line(a, z(b.PC1), z(b.value), c)
    corrlabel(a, r.r, r.q)
    a.set_xlabel("IFN and cycle (z)")
    a.set_ylabel("B cell IFN (z)")
feat = "IL1R2-associated myeloid response"
b = rd("matched_points").query("feature==@feat and matched_to=='MonoMac'")
t = rd("matched_tracking").query("feature==@feat and matched_to=='MonoMac'")
gi = rd("individual_genes").query("subset=='MonoMac'").copy()
for k, x, ss, title, c in [
    ("F", 0, "MonoMac", "MNP  ·  IL1R2 program", BLUE),
    ("G", 61, "Total", "All cells  ·  IL1R2 program", PURPLE),
    ("H", 122, "gene", "MNP  ·  IL1R2 gene", RED),
]:
    a = p.panel(k, (x, 113, 61, 57), title, (13, 12, 4, 11))
    if ss == "gene":
        v = rd("gene_points").query("gene=='IL1R2' and subset=='MonoMac'")
        r = gi[gi.gene.eq("IL1R2")].iloc[0]
    else:
        v = b[b.subset.eq(ss)]
        r = t[t.subset.eq(ss)].iloc[0]
    assert np.isclose(np.corrcoef(v.blood, v.ileum)[0, 1], r.r)
    line(a, v.blood, v.ileum, c)
    corrlabel(a, r.r, r.q)
    a.set_xlabel("Blood (z)")
    a.set_ylabel("Ileum (z)")
    a.set_xticks(np.arange(np.ceil(v.blood.min() / 2), np.floor(v.blood.max() / 2) + 1) * 2)
a = p.panel("I", (0, 170, 85, 62), "IL1R2 program members in MNP", (22, 13, 15, 11))
s = gi[(gi.q < 0.05) | gi.gene.eq("IL1R2")].sort_values("r", ascending=False)
forest(
    a,
    s.rename(columns={"r": "delta"}),
    [BLUE if r != "IL1R2" else RED for r in s.gene],
    list(s.gene),
    (-0.25, 0.83),
    "Blood–ileum r (95% CI)",
)
a.set_xticks([-0.2, 0, 0.2, 0.4, 0.6, 0.8])
a.text(0.39, 1.04, "64 CD donors", ha="center", transform=a.transAxes)
a = p.panel("J", (85, 170, 98, 62), "Lineage versus all-cell scores", (38, 13, 16, 11))
d = rd("tracking_difference").query("q<.05").sort_values("delta", ascending=False)
glabels = ["IL1R2", "ADAM12 / IL23R", "SLC4A10 / IL23R", "SLC4A10 / IL23R", "ADAM12 / IL23R"]
glabels = [("MNP" if c == "MonoMac" else "T") + " · " + t for c, t in zip(d.cluster, glabels)]
forest(
    a,
    d,
    [BLUE if u == "MonoMac" else TEAL for u in d.cluster],
    glabels,
    (-1.18, 1.18),
    "Difference in r (95% CI)",
)
a.set_xticks([-1, -0.5, 0, 0.5, 1])
a.text(0.42, 1.04, "Blood–ileum", ha="center", transform=a.transAxes)
p.save()
