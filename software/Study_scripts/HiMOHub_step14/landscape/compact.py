from map import *

p = Page("F2", 244)
y = 43
h = 133
p.panel("A", (0, 0, 123, 178), "85 programs across 33 cell classes").axis("off")
p.panel("B", (123, 0, 60, 178), "Bulk tissue replication").axis("off")
ramp(p, 85, 4, 30, zmap, "Row z", "−2", "2")
ramp(p, 157, 9, 21, qmap, "Signed −log10 q", "−6", "6")
sub = bulk[bulk.q < 0.05].groupby("setting").size()
v = [s for s in cols if sub.get(s, 0) >= 3]
print("sites", len(v), v)
# Show microanatomical effects alongside all cell classes.
l1 = {
    **short,
    "T": "T cells",
    "MonoMac": "MNP",
    "Oligodendrocyte": "Oligo.",
    "Neutrophil": "Neut.",
    "Mast": "Mast",
    "Eosinophil": "Eos.",
    "Adipocyte": "Adipo.",
    "Endothelial": "Endoth.",
    "Neuron": "Neurons",
    "Platelet": "Plt / MK",
    "Basophil": "Baso.",
    "Cardiomyocyte": "Cardiac",
    "Epithelial": "Epi.",
    "Fibroblast": "Fibro.",
    "Astrocyte": "Astro.",
    "Cholangiocyte": "Cholang.",
    "Chondrocyte": "Chondro.",
    "Melanocyte": "Melano.",
    "Odontoblast": "Odont.",
    "Mesothelial": "Mesoth.",
    "Stellate": "Stellate",
    "Hepatocyte": "Hep.",
    "Erythroid": "Eryth.",
    "Mural": "Mural",
    "Plasma": "Plasma",
}
mat(p, 48, y, 73, h, U.loc[order], zmap, 2)
stripe(p, 48, y - 2.5, 73, [LINE[i] for i in seq])
for j, i in enumerate(seq):
    xx = 48 + 73 * (j + 0.5) / 33
    yy = y - 3.4 - 16 * (j % 2)
    if j % 2:
        p.fig.lines.append(
            mpl.lines.Line2D(
                [xx / p.w, xx / p.w],
                [1 - (y - 3) / p.h, 1 - (yy + 1) / p.h],
                lw=0.48,
                color=LINE[i],
                transform=p.fig.transFigure,
            )
        )
    text(p, xx, yy, l1[i], ha="center", va="bottom", rotation=90)
ax = mat(p, 125, y, 56, h, bmat[v], qmap, 6)
for j in range(1, len(v)):
    ax.axvline(j - 0.5, c="#cad7dd", lw=0.32)
striplabels(p, 125, y - 1, 56, v)
# Select names with the strongest cross-system support, spread extra labels across the remaining groups.
ids = [k for k in range(85) if lab.iloc[k].bulk_pan_q < 0.05 or pd.notna(lab.iloc[k].cell_BH)]
for k in [
    i
    for i, r in enumerate(lab.itertuples())
    if r.Index
    in ("PF060", "PF019", "PF030", "PF007", "PF002", "PF029", "PF048", "PF074", "PF056", "PF078")
] + list(range(0, 85, 4)):
    if min(abs(j - k) for j in ids) >= 3:
        ids.append(k)
ids = sorted(ids)
from sklearn.isotonic import IsotonicRegression

ideal = (np.array(ids) + 0.5) * h / 85
d = 4.35
pos = IsotonicRegression(y_min=1.2, y_max=h - 1 - d * (len(ids) - 1)).fit_transform(
    range(len(ids)), ideal - d * np.arange(len(ids))
) + d * np.arange(len(ids))
text(p, 1, y - 7, "Program", weight="bold")
text(p, 40, y - 7, "Gene", weight="bold", ha="right")
for k, iy, yy in zip(ids, ideal, pos):
    r = lab.iloc[k]
    nm = r.short
    u = {
        "Scavenger receptors": "Scavenger",
        "Complement / ECM": "C1q and ECM",
        "Vascular response": "Vascular",
        "IL1R2 response": "IL1R2",
        "Early response": "Early response",
        "CHI3L2 response": "CHI3L2",
        "Lymphatic EC": "Lymphatic",
        "S100 response": "S100",
    }
    nm = u.get(nm, nm)
    if "/" in nm:
        nm = nm.split("/")[0].strip()
    if nm == r.lead:
        nm = {"Marker defined": "Expression", "Inflammation": "Inflammatory"}.get(r.theme, r.theme)
    if len(nm) > 14:
        nm = nm[:13] + "."
    text(p, 1, y + yy, nm, weight="bold" if r.bulk_pan_q < 0.05 else "normal")
    tx = r.lead
    if len(tx) > 8:
        tx = min(r.representatives.split("|")[:3], key=len)
    if len(tx) > 8 and len(nm) > 9:
        nm = "RNA"
    text(p, 41.5, y + yy, tx, ha="right")
    p.fig.lines.append(
        mpl.lines.Line2D(
            [42.5 / p.w, 47.85 / p.w],
            [1 - (y + yy) / p.h, 1 - (y + iy) / p.h],
            lw=0.48,
            color="#728597",
            transform=p.fig.transFigure,
        )
    )
text(p, 1, 13, "Score key", weight="bold", size=10)
for j, (c, l) in enumerate([("#d6dde2", "No estimate"), ("#ffffff", "Bulk q ≥ 0.05")]):
    a = p.sub((1, 17 + j * 5, 3, 3))
    a.set(xticks=[], yticks=[], facecolor=c)
    [t.set_visible(True) for t in a.spines.values()]
    text(p, 6, 18.7 + j * 5, l)
# Family level and lineage-specific disease tests.
a = p.panel("C", (0, 178, 104, 66), "Cross-system increases", (42, 11, 21, 10))
g = pan[pan.q.lt(0.05)].sort_values("q")
m = len(g)
a.set(ylim=(m - 0.5, -0.5), xlim=(0, 15), xlabel="Disease–site pairs", xticks=[0, 5, 10, 15])
pnames = [
    "IFN response",
    "Cell cycle",
    "S100 response",
    "Vascular response",
    "Cell stress",
    "Early response",
    "OSM / HBEGF",
    "CHI3L2 response",
    "Cytotoxicity",
    "IL4I1 / IDO1",
    "Scavenger receptors",
]
for j, (k, t) in enumerate(g.iterrows()):
    a.hlines(j, 0, t.up_contexts, color=TEAL, lw=1.4)
    a.plot(t.up_contexts, j, "o", ms=5, color=BLUE)
    a.text(16, j, "%.1e" % t.q if t.q < 0.001 else "%.3f" % t.q, va="center")
a.set_yticks(range(m), pnames)
a.tick_params(axis="y", length=0)
a.text(16, -1.1, "q", weight="bold")
b = p.panel("D", (104, 178, 79, 66), "Donor-level recurrence", (24, 11, 22, 10))
f = found.sort_values("q")
b.set(ylim=(len(f) - 0.5, -0.5), xlim=(0, 5.1), xticks=[0, 1, 2, 3, 4, 5], xlabel="−log10 q")
b.axvline(-np.log10(0.05), ls=":", color="black", lw=0.8)
desc = {"PF004": "IFN", "PF016": "IL1R2", "PF011": "S100", "PF014": "C1q / ECM"}
for j, (_, row) in enumerate(f.iterrows()):
    yy = -np.log10(row.q)
    b.hlines(j, 0, yy, color=PURPLE, lw=1.4)
    b.plot(yy, j, "o", ms=5, color=RED)
    b.text(5.23, j, desc[row.program], va="center")
b.set_yticks(
    range(len(f)),
    f.cluster.replace(
        {
            "MonoMac": "MNP",
            "MonoMac.06": "CDKN1C+",
            "MonoMac.05": "C1QA+",
            "T": "T cells",
            "B": "B cells",
        }
    ),
)
b.tick_params(axis="y", length=0)
p.save()
