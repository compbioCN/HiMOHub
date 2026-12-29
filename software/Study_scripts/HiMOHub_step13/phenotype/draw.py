"""F9. Render the molecular coordinates and cross-study tests at print size."""

from himofig import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from scipy import stats as ss

p = Page("F9", 247)


def get(f):
    return pd.read_table(f + ".tsv", dtype={"disease_id": str})


def out(f, x):
    pd.DataFrame(x).to_csv(f + ".tsv", sep="\t", index=False)


legs = []
tests = []


def panel(id, box, title, pad, source, legend, test, detail):
    legs.append(
        dict(figure="F9", panel="F9" + id, data="phenotype/" + source + ".tsv", legend=legend)
    )
    tests.append(
        dict(panel="F9" + id, test=test, data="phenotype/" + source + ".tsv", detail=detail)
    )
    return p.panel(id, box, title, pad)


def heat(a, A, lm, cmap, xt, yt):
    im = a.imshow(A, vmin=lm[0], vmax=lm[1], aspect="auto", interpolation="nearest", cmap=cmap)
    a.set_xticks(np.arange(len(xt)), xt)
    a.set_yticks(np.arange(len(yt)), yt)
    a.tick_params(length=0, pad=3)
    for s in a.spines.values():
        s.set_visible(False)
    return im


def bar(im, box, vals, lab):
    cax = p.sub(box)
    cb = p.fig.colorbar(im, cax=cax, orientation="horizontal", ticks=vals)
    cax.tick_params(length=1, pad=1)
    cax.text(-0.18, 0.5, lab, ha="right", va="center", transform=cax.transAxes)
    cb.outline.set_visible(False)


cm = LinearSegmentedColormap.from_list("hub", [BLUE, "#fffaf8", RED])
cr = LinearSegmentedColormap.from_list("r", ["#fbf4ec", GOLD, TEAL, BLUE])
order = ["SLE", "Crohn", "Sepsis", "RA", "JDM"]
src = ["SLE", "CD", "Sepsis", "RA", "JDM"]
cols = {"SLE": PURPLE, "Crohn": TEAL, "Sepsis": RED, "RA": BLUE, "JDM": PAL[3]}
pc = ["PC1", "PC2", "PC3"]
axis = ["IFN", "Early", "IL1R2"]
L = get("loadings")
X = get("donor_scores")
AA = panel(
    "A",
    (0, 0, 183, 56),
    "Blood programs in 309 donors",
    (43, 15, 34, 2),
    "donor_scores",
    "Rows show lineage-specific, covariate-adjusted scores. Columns are individual case donors ordered by the interferon and cell-cycle axis within each study. The first two genes of each program are shown at right. Column widths differ between studies. CD, Crohn disease. JDM, juvenile dermatomyositis. RA, rheumatoid arthritis. SLE, systemic lupus erythematosus. MNP denotes monocytes and macrophages.",
    "Descriptive",
    "Cases with at least 20 cells and 10,000 mapped counts in each of the two lineages. No disease mean comparison.",
)
AA.axis("off")
start = 43
for k, (d, lab, w) in enumerate(zip(order, src, [37, 28, 14, 11, 11])):
    a = p.sub((start, 15, w, 39))
    Z = X[X.source == d].sort_values("PC1")
    im = heat(a, Z[L.feature].T, (-2, 2), cm, [], L.feature if k == 0 else [])
    a.set_title(f"{lab} ({len(Z)})" if k < 2 else lab, size=9, pad=8)
    a.plot([0, 1], [1.025, 1.025], c=cols[d], lw=1.7, transform=a.transAxes, clip_on=False)
    if k == 4:
        for j, z in enumerate(L.genes):
            a.text(w * 0 + len(Z) + 0.8, j, ", ".join(z.split("|")[:2]), va="center")
    start += w + 1
bar(im, (145, 1.7, 31, 2), [-2, 0, 2], "Program z score")
names = [
    "MNP IFN",
    "T IFN",
    "MNP early",
    "T early",
    "MNP S100",
    "MNP IL1R2",
    "T cycle",
    "Cytotoxic T",
]
a = panel(
    "B",
    (0, 56, 62, 56),
    "SLE loadings",
    (24, 8, 4, 13),
    "loadings",
    "Principal component loadings estimated in 162 SLE donors and fixed before projection to four other cohorts. IFN denotes an interferon and T-cell cycle axis. Early denotes an immediate early response. IL1R2 denotes a contrast with the S100 inflammatory response. Together these axes explain 71.8% of the adjusted variance in the discovery cohort.",
    "Principal component analysis",
    "Variance explained is reported in phenotype/variance.tsv.",
)
im = heat(a, L[pc], (-0.8, 0.8), cm, axis, names)
bar(im, (31, 105.7, 25, 1.9), [-0.8, 0, 0.8], "Loading")
Y = get("split_signal")
a = panel(
    "C",
    (62, 56, 58, 56),
    "Disjoint gene sets",
    (18, 8, 4, 13),
    "split_signal",
    "Each program was split into odd and even member ranks. Loadings from the full SLE panel were used in both halves. Colors give the correlation of their scores across donors. Outlines mark BH q < 0.05. This measures internal consistency in SLE and projectability in other studies.",
    "Two-sided partial Pearson correlation",
    "15 tests, BH adjusted. Covariate ranks and residual degrees of freedom are supplied in cohorts.tsv and split_signal.tsv.",
)
A = Y.pivot(index="source", columns="axis", values="r").loc[order, pc]
q = Y.pivot(index="source", columns="axis", values="q").loc[order, pc]
im = heat(a, A, (0, 1), cr, axis, src)
for r, c in zip(*np.where(q < 0.05)):
    a.add_patch(Rectangle((c - 0.44, r - 0.455), 0.88, 0.91, ec="black", fc="none", lw=0.85))
bar(im, (85, 105.7, 28, 1.9), [0, 0.5, 1], "Partial r")
a = panel(
    "D",
    (120, 56, 63, 56),
    "Four external cohorts",
    (14, 9, 4, 13),
    "mixture_validation",
    "Changes in log likelihood per donor relative to one Gaussian. Mixtures with full covariance were trained in SLE and projected onto 147 donors from four studies. Points are means with equal weight per study and 95% within-study bootstrap intervals. The one-component model also minimized the Bayesian information criterion in SLE.",
    "Bootstrap intervals",
    "10,000 stratified resamples. These intervals are conditional on discovery parameters and cohort normalization.",
)
V = get("mixture_validation").query('source=="Equal source"')
a.axhline(0, lw=0.9, color="black", ls="--")
for i, m in enumerate(V.itertuples()):
    a.plot([m.k] * 2, [m.lo, m.hi], c=BLUE, lw=1.8)
    a.scatter(m.k, m.gain, c=BLUE, s=25, zorder=4)
a.set(
    xticks=[2, 3, 4],
    xlim=(1.5, 4.5),
    ylim=(-0.3, 0.06),
    yticks=[-0.3, -0.2, -0.1, 0],
    xlabel="Mixture components",
    ylabel="Log likelihood gain",
)


def dot(a, x, y, c, line, sz=10):
    x, y = np.asarray(x), np.asarray(y)
    r = np.corrcoef(x, y)[0, 1]
    tx = np.linspace(x.min(), x.max(), 80)
    a.scatter(x, y, s=sz, color=c, edgecolors="white", linewidths=0.32, alpha=0.87)
    a.plot(tx, r * tx, color="black", lw=1)
    a.set_ylim(y.min() - 0.28, y.max() + (y.max() - y.min()) * 0.33)
    a.text(0.055, 0.965, line, ha="left", va="top", transform=a.transAxes, linespacing=1.19)


def plain(q):
    return "q < 0.001" if q < 0.001 else "q = " + f"{q:.3f}"


P = get("paired_donors")
for i, (letter, name, lab, title) in enumerate(
    [
        ("E", "Crohn", "B · IFN response", "CD blood"),
        ("F", "Sepsis", "B · IFN response", "Sepsis blood"),
        ("G", "Crohn", "Ileal MonoMac · IFN response", "CD blood and ileum"),
    ]
):
    z = P[(P.source == name) & (P.target == lab)]
    t = get("outcomes")
    t = t[(t.source == name) & (t.target == lab) & (t.axis == "PC1")].iloc[0]
    a = panel(
        letter,
        (i * 61, 112, 61, 55),
        title + f" (n = {len(z)})",
        (13, 8, 4, 12),
        "outcomes",
        f"Association between the blood IFN and cycle axis and "
        + (
            "a B-cell interferon score in a lineage excluded from fitting."
            if i != 2
            else "an ileal monocyte and macrophage interferon score from the same donor."
        )
        + " Each dot is a donor. Both measures are residualized and standardized. Lines show ordinary least squares fits.",
        "Two-sided partial Pearson correlation",
        f"n = {len(z)}, r = {t.r:.4f}, P = {t.p:.5g}, q = {t.q:.5g}. BH across 57 outcomes. Coordinates in phenotype/paired_donors.tsv.",
    )
    dot(
        a,
        ss.zscore(z.PC1),
        ss.zscore(z.value),
        cols[name],
        f"r = {t.r:.2f}\n" + plain(t.q),
        sz=14 if i == 1 else 10,
    )
    a.set(
        xlabel="Blood IFN axis (SD)", ylabel="Ileal MNP IFN (SD)" if i == 2 else "B-cell IFN (SD)"
    )
H = get("bulk_signal")
D = {
    "01.01": "RA",
    "01.02": "SLE",
    "01.03": "axSpA",
    "01.04": "Sjögren",
    "01.05": "SSc",
    "01.07": "DM",
    "01.08": "Behçet",
    "01.11": "Still",
    "01.12": "AAV",
    "02.01": "CD",
    "02.05": "PBC",
    "02.07": "Pancreatitis",
    "02.09": "Celiac",
    "03.01": "Asthma",
    "04.01": "MS",
    "06.01": "Psoriasis",
    "06.02": "Eczema",
    "09.01": "Sepsis",
}
a = panel(
    "H",
    (0, 167, 61, 80),
    "Bulk blood and PBMC",
    (22, 7, 4, 12),
    "bulk_signal",
    "Within-study correlations between disjoint gene sets after summing weights across source lineages. Each row shows the median across available studies, totaling 38 source groups with 2,527 case units. The bulk projection does not resolve cell types. PBMC, peripheral blood mononuclear cells. axSpA, axial spondyloarthritis. SSc, systemic sclerosis. DM, dermatomyositis. AAV, ANCA-associated vasculitis. PBC, primary biliary cholangitis. MS, multiple sclerosis.",
    "Within-study partial Pearson correlation",
    "BH across 114 tests. Medians across studies are descriptive. The sample unit and covariates are recorded in bulk_scope.tsv.",
)
M = H.pivot_table(index="disease_id", columns="axis", values="r", aggfunc="median").sort_values(
    "PC1", ascending=False
)
im = heat(
    a,
    M[pc],
    (-0.5, 1),
    LinearSegmentedColormap.from_list("med", [RED, "#fffaf8", TEAL, BLUE]),
    axis,
    [D[k] for k in M.index],
)
bar(im, (26, 241, 29, 1.7), [-0.5, 0, 0.5, 1], "Median r")
a = panel(
    "I",
    (61, 167, 65, 80),
    "Mucosal IFN axis",
    (22, 10, 4, 15),
    "mucosa_average",
    "The same lineage-collapsed weights applied to mucosal RNA from 118 people with CD and 68 with ulcerative colitis (UC). Shown are all nine mean partial correlations at BH q < 0.05 and their 95% intervals. Histology was adjusted for serum IPSS. Protein and serum IPSS analyses were adjusted for histology. All models include age, sex, site, procedure, center and three lineage markers. Associations are pooled across diagnoses.",
    "Inverse variance mean of Fisher z correlations",
    "BH across 234 axis and outcome pairs. Independent significance in both diseases is a different test reported in mucosa_joint.tsv.",
)
Z = get("mucosa_average").query("q < .05")
assert len(Z) == 9 and set(Z.axis) == {"PC1"}
a.axvline(0, color="black", lw=0.8, ls="--")
for i, v in enumerate(Z.itertuples()):
    color = PURPLE if v.target == "Histology" else RED if v.target == "Serum IPSS" else BLUE
    a.plot([v.lo, v.hi], [i] * 2, c=color, lw=1.4)
    a.scatter(v.r, i, s=20, c=color)
a.set(
    yticks=np.arange(len(Z)),
    yticklabels=[
        g.removeprefix("Serum ").replace("-gamma", "-γ").replace("-alpha", "-α") for g in Z.target
    ],
    ylim=(len(Z) - 0.5, -0.65),
    xlim=(-0.03, 0.55),
    xticks=[0, 0.25, 0.5],
    xlabel="Pooled partial r",
)
a.text(0.98, 1.01, "q < 0.05", ha="right", va="bottom", transform=a.transAxes)
for i, (dx, letter) in enumerate([("CD", "J"), ("UC", "K")]):
    z = get("mucosa_IPSS").query("dx==@dx")
    t = get("mucosa_increment")
    t = t[(t.dx == dx) & (t.target == "Serum IPSS") & (t.variable == "IFN + cycle given IFN")].iloc[
        0
    ]
    a = panel(
        letter,
        (126, 167 + 40 * i, 57, 40),
        dx + " beyond IFN alone",
        (13, 8, 4, 11),
        "mucosa_increment",
        f"Incremental association between the mucosal projection and serum IPSS in {len(z)} patients with {dx} after controlling for the interferon program alone, histology and covariates from panel I. Points are patients. Lines show ordinary fits. These exploratory estimates do not establish a difference between diseases.",
        "Two-sided partial Pearson correlation",
        f"n = {len(z)}, r = {t.r:.4f}, P = {t.p:.5g}, q = {t.q:.5g}. BH across 16 incremental tests.",
    )
    dot(a, z.adjusted_axis, z.adjusted_IPSS, TEAL if dx == "CD" else PURPLE, plain(t.q), sz=7)
    a.set(xlabel="Residual axis (SD)", ylabel="IPSS (SD)")
p.save()
out("panels", legs)
out("stats", tests)
