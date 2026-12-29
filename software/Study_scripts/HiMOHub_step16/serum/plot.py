from himofig import *
from analyze import read, save, prev, D, cat
from matplotlib.colors import LinearSegmentedColormap
from scipy import stats as st
import qa_pdf

p = Page("F7", 247)
dxcolors = [PURPLE, TEAL]
pal = LinearSegmentedColormap.from_list("div", [BLUE, "#9FBCD9", "#FFFCF5", "#F4AB78", RED])
pos = LinearSegmentedColormap.from_list("seq", ["#F1F6FA", "#A9DED5", TEAL, "#5095B3", "#5476B1"])


def txt(x, y, t, **k):
    p.fig.text(x / 183, 1 - y / 247, t, va="center", **k)


def key(x, y, cs, ns, dx=15):
    for i, (co, nm) in enumerate(zip(cs, ns)):
        a = p.sub((x + i * dx, y - 1.5, 3, 3))
        a.axis("off")
        a.scatter(0.5, 0.5, s=14, c=co)
        txt(x + i * dx + 3.3, y, nm)


def colbar(x, y, w, t, low, high, pal):
    a = p.sub((x, y, w, 2))
    a.imshow(np.linspace(0, 1, 256)[None, :], cmap=pal, aspect="auto")
    a.axis("off")
    txt(x - 1, y + 1, t + "  " + low, ha="right")
    txt(x + w + 1, y + 1, high)


def heat(a, vals, cmap, vmin, vmax):
    a.imshow(vals.values, aspect="auto", vmin=vmin, vmax=vmax, cmap=cmap, interpolation="nearest")
    a.set_yticks(range(len(vals)), vals.index)
    a.set_xticks(range(vals.shape[1]), vals.columns)
    a.tick_params(length=0)
    a.spines[:].set_visible(False)


def rowshade(a, names):
    for j in range(0, len(names), 2):
        a.axhspan(j - 0.5, j + 0.5, color="#ECF2F7", zorder=-10)
    a.axvline(0, c="#697A86", lw=0.6, zorder=-3)
    a.set(yticks=np.arange(len(names)), yticklabels=names, ylim=(len(names) - 0.5, -0.5))
    a.tick_params(axis="y", length=0)
    a.spines["left"].set_visible(False)


def mark(a, x, l, h, y, c, solid=True, shape="o"):
    a.plot([l, h], [y, y], color=c, lw=1.1)
    a.scatter(
        x, y, marker=shape, s=17, color=c if solid else "white", edgecolor=c, lw=0.95, zorder=3
    )


def zero(a):
    a.axvline(0, c="#8897A1", lw=0.6, zorder=-3)
    a.axhline(0, c="#8897A1", lw=0.6, zorder=-3)


def scatter(a, x, y, c):
    x = np.array(x)
    y = np.array(y)
    a.scatter(x, y, s=13, facecolor=c, alpha=0.80, edgecolor="white", lw=0.25, zorder=2)
    X = np.c_[np.ones(len(x)), x]
    m = np.linalg.lstsq(X, y, rcond=None)[0]
    xx = np.linspace(x.min(), x.max(), 80)
    g = np.c_[np.ones(len(xx)), xx]
    yhat = g @ m
    a.plot(xx, yhat, c="black", lw=0.85)
    se = np.sqrt(
        np.sum((g @ np.linalg.inv(X.T @ X)) * g, axis=1) * np.sum((y - X @ m) ** 2) / (len(y) - 2)
    ) * st.t.ppf(0.975, len(y) - 2)
    a.fill_between(xx, yhat - se, yhat + se, color=c, alpha=0.14, lw=0)


def fmt(q):
    return "q < 0.001" if q < 0.001 else f"q = {q:.3f}"


a = p.panel("A", (0, 0, 58, 54), "Gut histology", (19, 15, 2, 6))
old = read("ibdome_shared", prev).query("q_adj<.05").sort_values("q_adj").set_index("feature")
new = read("BloodMeta").query("model=='Serum'").set_index("program")
v = old[["beta_CD", "beta_UC"]].join(new[["CD", "UC"]])
v.index = old.lead
v.columns = ["CD", "UC", "CD", "UC"]
heat(a, v, pos, 0, 0.6)
a.axvline(1.5, lw=1.5, c="white")
for i, k in enumerate(old.index):
    for j in [0, 1]:
        a.scatter(j, i, s=7, c="black", lw=0)
    if new.loc[k, "q_joint"] < 0.05:
        for j in [2, 3]:
            a.scatter(j, i, s=7, c="black", lw=0)
txt(28, 12.2, "IPSS", ha="center")
txt(46.5, 12.2, "+ PCs", ha="center")
colbar(23, 6.5, 20, "Slope", "0", "0.6", pos)
a = p.panel("B", (58, 0, 63, 54), "Shared tissue signals", (15.5, 13, 14.5, 12))
t = read("BloodModel").query("model=='Serum'")
ii = ["PF003", "PF019", "PF037"]
rowshade(a, ["Ig", "Matrix", "CD1"])
a.set(xlim=(-0.04, 0.88), xticks=[0, 0.4, 0.8], xlabel="Histology slope")
for i, k in enumerate(ii):
    for d, j, c in zip(["CD", "UC"], [-0.16, 0.16], dxcolors):
        r = t[(t.program == k) & (t.dx == d)].iloc[0]
        mark(a, r.beta, r.lo, r.hi, i + j, c)
    a.text(
        1.05,
        i,
        format(new.loc[k, "q_joint"], ".4f"),
        transform=a.get_yaxis_transform(),
        va="center",
    )
a.text(1.13, -0.63, "q", transform=a.get_yaxis_transform(), va="center", weight="bold")
key(60, 9, dxcolors, ["CD (118)", "UC (68)"], 20)
a = p.panel("C", (121, 0, 62, 54), "Adding tissue RNA", (17.4, 11.7, 4, 12))
u = read("Holdout").query("base=='Serum'")
rowshade(a, ["Berlin", "Erlangen", "Pooled"] * 2)
a.set(xlim=(-1.32, 2.06), xticks=[-1, 0, 1, 2], xlabel="MAE reduction")
for i, dx in enumerate(["CD", "UC"]):
    for j, k in enumerate(["Berlin", "Erlangen", "Both"]):
        z = u[(u.dx == dx) & (u.holdout == k)].iloc[0]
        mark(a, z.gain, z.lo, z.hi, i * 3 + j, dxcolors[i], z.q < 0.05, "D" if j == 2 else "o")
key(124, 8.5, dxcolors, ["CD", "UC"], 11)
txt(147, 8.5, "Filled q < 0.05")
# Lineage separation
a = p.panel("D", (0, 54, 63, 51), "Ig program in gut cells", (16.7, 11.6, 1.7, 6))
lin = read("ReplicationLineage").groupby("lineage").mean(numeric_only=True)
gs = ["MZB1", "JCHAIN", "IGHG2", "IGHA1", "DUOX2", "DUOXA2", "LCN2", "SAA1", "S100A8", "CXCL1"]
v = lin.loc[["Plasma", "B", "T", "Epithelial", "MonoMac", "Fibroblast"], gs].T
v = (v.sub(v.mean(1), axis=0)).div(v.std(1), axis=0)
v.columns = ["PC", "B", "T", "Epi", "MP", "Fib"]
heat(a, v, pal, -2, 2)
colbar(27, 60.7, 20, "Gene z", "−2", "2", pal)
a = p.panel("E", (63, 54, 61, 51), "Serum-adjusted effects", (19, 11, 4, 12))
s = read("Parts").query('model=="Serum"')
rowshade(a, ["Ig set", "Other", "IgG", "IgA", "MZB1", "DUOX2"])
a.set(xlim=(-0.34, 0.96), xticks=[0, 0.4, 0.8], xlabel="Histology slope")
key(65, 62, dxcolors, ["CD", "UC"], 11)
txt(89, 62, "Filled q < 0.05")
for i, g in enumerate(["Ig genes", "Other genes", "IgG", "IgA", "MZB1", "DUOX2"]):
    for dx, j, c in zip(["CD", "UC"], [-0.19, 0.19], dxcolors):
        r = s[(s.g == g) & (s.dx == dx)].iloc[0]
        mark(a, r.beta, r.lo, r.hi, i + j, c, r.q < 0.05)
a = p.panel("F", (124, 54, 59, 51), "Lineage enrichment", (20, 12, 3, 12))
z = read("LineageTests")
rowshade(a, ["MZB1", "DUOX2"])
a.set(xlim=(-0.45, 8.5), xticks=[0, 4, 8], xlabel="Δlog2(CPM + 1)")
key(125, 62.5, [RED, BLUE], ["GSE266616", "GSE282122"], 27)
for i, k in enumerate(["MZB1", "DUOX2"]):
    for dx, j, c in zip(["GEO/GSE266616", "GEO/GSE282122"], [-0.13, 0.13], [RED, BLUE]):
        r = z[(z.gene == k) & (z.study == dx)].iloc[0]
        mark(a, r["mean"], r.lo, r.hi, i + j, c)
    a.text(
        0.05 if i == 0 else 0.37,
        i + 0.32 if i == 0 else i + 0.19,
        "Plasma cells" if i == 0 else "Epithelial cells",
        ha="left",
        va="center",
        transform=a.get_yaxis_transform(),
    )
    a.text(
        0.08 if i == 0 else 0.42,
        i - 0.19 if i == 0 else i - 0.14,
        "q < 0.001",
        ha="left",
        va="center",
        transform=a.get_yaxis_transform(),
    )
# Regional contrasts
s = read("location_deltas")
T = read("Location")
parts = read("PairedParts")
for j, (dx, k, y, tt) in enumerate(
    [
        ("CD", "MZB1", "hist", "CD tissue MZB1"),
        ("CD", "DUOX2", "hist", "CD tissue DUOX2"),
        ("CD", "MZB1", "DUOX2", "CD, 28 pairs"),
        ("UC", "MZB1", "DUOX2", "UC, 21 pairs"),
    ]
):
    x = 45.75 * j
    a = p.panel("GHIJ"[j], (x, 105, 45.75, 47), tt, (10.7, 11, 3, 12))
    t = s[s.dx == dx]
    r = T[(T.dx == dx) & (T.a == k) & (T.b == y)].iloc[0]
    zero(a)
    scatter(a, t[k], t[y], dxcolors[dx == "UC"])
    a.set(xlabel="Δ" + k, ylabel="Δhistology" if y == "hist" else "Δ" + y)
    if y == "hist":
        a.set(ylim=(-7.0, 11.0), yticks=[-5, 0, 5, 10])
    else:
        a.set(xlim=(-2.4, 6.4), ylim=(-5.3, 9.3), xticks=[-2, 0, 2, 4, 6], yticks=[-4, 0, 4, 8])
    q = parts.query("dx==@dx and g==@k").q.iloc[0] if y == "hist" else r.q
    txt(x + 22.8, 113.2, f"ρ = {r.rho:.2f}, " + fmt(q), ha="center")
# External expression, within cases, across regions
a = p.panel("K", (0, 152, 62, 47), "18 external gut studies", (12, 11, 3, 12))
w = (
    read("ExternalAll")
    .query("used and gene in ['MZB1','DUOX2']")
    .pivot(index=["project", "site", "dx"], columns="gene", values="effect")
    .reset_index()
)
zero(a)
for dx, c in zip(["CD", "UC"], dxcolors):
    t = w[w.dx == dx]
    a.scatter(t.MZB1, t.DUOX2, s=20, color=c, lw=0.35, edgecolor="white")
a.set(
    xlabel="MZB1 (SD)",
    ylabel="DUOX2 (SD)",
    xticks=[0, 1, 2, 3],
    yticks=[0, 1, 2],
    xlim=(-0.45, 3.6),
    ylim=(-0.15, 2.5),
)
key(2, 160, dxcolors, ["CD", "UC"], 11)
txt(26, 160, "Both q < 0.001")
a = p.panel("L", (62, 152, 61, 47), "Within-study ρ", (14.5, 11, 4, 12))
w = read("ExternalCoexpression").query("used")
v = read("Coexpression")
rowshade(a, ["Cases", "Ref."])
a.set(xlim=(-0.92, 1.04), xticks=[-0.8, 0, 0.8], xlabel="MZB1 and DUOX2")
for i, (k, c) in enumerate(zip(["case", "reference"], [RED, BLUE])):
    t = w[w.arm == k].sort_values("rho")
    a.scatter(
        t.rho,
        i - 0.17 + (np.arange(len(t)) - (len(t) - 1) / 2) * 0.025,
        c=c,
        s=12,
        lw=0.27,
        edgecolor="white",
    )
    r = v[v.arm == k].iloc[0]
    mark(a, r["mean"], r.lo, r.hi, i + 0.2, "black", r.q < 0.05, "D")
txt(93, 160, "Cases q = 0.029", ha="center")
a = p.panel("M", (123, 152, 60, 47), "Colorectal biopsies", (20, 11.5, 4, 12))
r = read("SiteModels").query('region=="First colorectal biopsies"')
rowshade(a, ["MZB1", "DUOX2", "Pair"])
a.set(xlim=(-0.31, 1.52), xticks=[0, 0.6, 1.2], xlabel="Biopsy slope")
for i, (k, l) in enumerate([("MZB1", "pathology"), ("DUOX2", "pathology"), ("MZB1", "DUOX2")]):
    for dx, j, c in zip(["CD", "UC"], [-0.16, 0.16], dxcolors):
        z = r[(r.a == k) & (r.b == l) & (r.dx == dx)].iloc[0]
        mark(a, z.beta, z.lo, z.hi, i + j, c, z.q < 0.05)
key(129, 160, dxcolors, ["CD (48)", "UC (50)"], 21)
s = read("therapy_points")
r = read("ResponseCorrelation")
for j, (dx, arm, name) in enumerate(
    [
        ("UC", "Treated", "Golimumab"),
        ("UC", "Placebo", "UC placebo"),
        ("CD", "Treated", "Ustekinumab"),
        ("CD", "Placebo", "CD placebo"),
    ]
):
    x = 45.75 * j
    a = p.panel("NOPQ"[j], (x, 199, 45.75, 48), name, (11.7, 11, 3, 12))
    w = s[(s.dx == dx) & (s.arm == arm)]
    z = r[(r.dx == dx) & (r.arm == arm)].iloc[0]
    zero(a)
    scatter(a, w.MZB1, w.DUOX2, dxcolors[dx == "UC"] if arm == "Treated" else BLUE)
    txt(x + 22.8, 207.1, f"ρ = {z.rho:.2f}, " + fmt(z.q), ha="center")
    a.set(xlabel="ΔMZB1 (SD)", ylabel="ΔDUOX2 (SD)")
    if dx == "UC":
        a.set(xlim=(-3.3, 2), ylim=(-5.7, 4.2), xticks=[-2, 0, 2], yticks=[-4, 0, 4])
    else:
        a.set(xlim=(-3.7, 3.2), ylim=(-3.9, 3.0), xticks=[-3, 0, 3], yticks=[-3, 0, 3])
p.save()
issues, docs, imgs = qa_pdf.audit("F7", p.dir.parent)
for k, x in [("issues", issues), ("files", docs), ("raster", imgs)]:
    pd.DataFrame(x).to_csv(D / ("audit_" + k + ".tsv"), index=False, header=False, sep="\t")
print(len(docs), issues)
