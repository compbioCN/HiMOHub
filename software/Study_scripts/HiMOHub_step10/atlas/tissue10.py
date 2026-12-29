from figures import *

p = Page("F3", 247)
a = p.panel("A", (0, 0, 59, 59), "Lineage share (pp)", (15, 12, 2, 17))
A = prior("abundance.tsv")
Z = (
    A[(A.denominator == "prop") & A.p.isin(blood)]
    .pivot(index="p", columns="cluster", values="beta")
    .reindex(index=blood, columns=["T", "NK", "B", "MonoMac", "DC", "Plasma"])
)
Z.index = bloodlab
grid(a, Z, [-17, 17])
key(p, (38, 4.5, 17, 1.7), cmap, [-17, 17], [-15, 0, 15])
a = p.panel("B", (59, 0, 60, 59), "SLE subtypes", (15, 9, 4, 13))
u = prior("paired_endpoints.tsv")
u = u[u.p == blood[0]]
line(a, True)
a.scatter(u.change, u.beta, s=22, c=[LINE[k] for k in u.lineage], edgecolor="white", lw=0.4)
for lab, xt, yt in [("T.02", -23, 1.2), ("M.07", 19, 1.25), ("M.01", -16, 1.59), ("M.04", 3, 1.84)]:
    a.text(xt, yt, lab, va="center")
a.set(
    xlabel="Subtype share (pp)",
    ylabel="IFN change (SD)",
    xlim=(-25, 32),
    ylim=(0.68, 2.02),
    xticks=[-20, 0, 20],
)
a = p.panel("C", (119, 0, 64, 59), "RNA share and state", (16, 12, 3, 13))
q = prior("decomposition.tsv")
q = q[
    ((q.p == blood[0]) | (q.p == "0e5c75_ileum")) & q.signature.isin(["E_DUOX", "T_IFN", "M_IFN"])
]
for j, (k, col) in enumerate(zip(["Total", "Mix", "State"], [PURPLE, TEAL, BLUE])):
    v = q[(q.term == k) & ((q.p == blood[0]) | (q.signature == "E_DUOX"))]
    x = np.arange(3) + 0.24 * (j - 1)
    a.bar(x, v.beta / 1e3, 0.22, color=col)
    a.vlines(x, v.lo / 1e3, v.hi / 1e3, color="black", lw=0.8)
line(a)
a.set(xticks=[0, 1, 2], xticklabels=["SLE T", "SLE M", "CD E"], ylabel="Change (10³ CPM)")
legend(
    a, ["Total", "Mix", "State"], [PURPLE, TEAL, BLUE], "lower center", 3, bbox_to_anchor=(0.42, 1)
)
a = p.panel("D", (0, 59, 60, 61), "SLE blood", (14, 9, 4, 13))
D = df("coupled_donors.tsv")
c = df("coupled.tsv")


def show(a, nm, k, title, lab):
    w = D[(D.p == nm) & (D.pair == k)]
    r = c.loc[(c.p == nm) & (c.pair == k), "r"].iloc[0]
    for t, col in enumerate([BLUE, RED]):
        b = w[w.case == t]
        a.scatter(b.res1, b.res2, c=col, alpha=0.67, s=7, edgecolors="none")
    g = np.quantile(w.res1, [0.005, 0.995])
    a.plot(g, g * r, lw=0.85, color="black")
    a.set(xlabel=lab[0], ylabel=lab[1])
    a.text(0.04, 0.9, f"r = {r:.2f}", transform=a.transAxes)
    legend(a, ["Ref", title], [BLUE, RED], "lower right", 2)


show(a, blood[0], 0, "SLE", ["T cell IFN", "Myeloid IFN"])
a = p.panel("E", (60, 59, 60, 61), "CD ileum", (14, 9, 4, 13))
show(a, "0e5c75_ileum", 2, "CD", ["Myeloid chemokines", "Epithelial DUOX"])
a = p.panel("F", (120, 59, 63, 61), "Disjoint IFN scores", (18, 9, 4, 13))
u = c[c.pair == 0].set_index("p").loc[blood + ["0e5c75_ileum", "5e9d99_ileum", "9fcb0b_gingiva"]]
fit(
    a,
    bloodlab + ["CD 1", "CD 2", "Gingiva"],
    u[["r", "lo", "hi"]].values,
    [RED if q < 0.05 else BLUE for q in u.q],
    "Partial correlation",
)
a.set_xlim(-0.72, 1.05)
a.set_xticks([-0.5, 0, 0.5, 1])
a = p.panel("G", (0, 120, 69, 66), "AD cortex", (21, 11, 3, 19))
v = df("brain.tsv")
b = v[(v.dx == "04.03") & (v.covars == "primary") & (v.age == 0)]
sc = [
    "Glial_lipid",
    "Glial_IFN",
    "Homeostasis",
    "Astro_reactive",
    "Vascular",
    "Barrier",
    "Glial_complement",
    "A_SOCS",
    "G_CCL3",
]
u = b.pivot(index="score", columns="cluster", values="beta").reindex(sc)
w = b.pivot(index="score", columns="cluster", values="q").reindex(sc)
u.index = [
    "Lipid",
    "IFN",
    "Resting",
    "Reactive",
    "Vascular",
    "Barrier",
    "C1Q / C3",
    "SOCS3",
    "CCL3",
]
u.columns = [{"Oligodendrocyte": "Oligodend."}.get(n, n) for n in u.columns]
grid(a, u, [-0.65, 0.65], cmap, rot=55)
ii, jj = np.where(w.values < 0.05)
a.scatter(jj + 0.5, ii + 0.5, s=9, c="black", lw=0.4, ec="white")
key(p, (34, 122, 27, 1.9), cmap, [-0.65, 0.65], [-0.6, 0, 0.6])
a = p.panel("H", (69, 120, 59, 66), "Microglial lipid genes", (17, 8, 4, 13))
v1 = df("lipid.tsv")
t = v1[
    (v1.lineage == "Microglia") & (v1.age == 0) & (v1["class"] == "gene") & (v1.gene != "All")
].sort_values("beta", ascending=False)
fit(a, t.gene, t[["beta", "lo", "hi"]].values, [RED if k < 0.05 else BLUE for k in t.q], ms=3)
a = p.panel("I", (128, 120, 55, 66), "Age and depth", (15, 12, 4, 13))
b = v[(v.dx == "04.03") & (v.cluster == "Microglia") & (v.score == "Glial_lipid")]
for i, (s, col) in enumerate(zip(["primary", "depth"], [BLUE, TEAL])):
    w = b[b.covars == s]
    x = np.arange(3) + 0.13 * (2 * i - 1)
    a.vlines(x, w.lo, w.hi, color=col, lw=1.3)
    a.scatter(x, w.beta, s=21, c=col)
a.set_xticks(range(3), ["All", "≥70", "≥80"])
a.set(xlabel="Age (years)", ylabel="Lipid change (SD)", ylim=(0, 0.98), xlim=(-0.45, 2.45))
legend(a, ["Base", "Depth"], [BLUE, TEAL], "lower center", 2, bbox_to_anchor=(0.41, 1))
a = p.panel("J", (0, 186, 62, 61), "Bulk transfer", (18, 9, 3, 13))
ef = prior("../evaluation/bulk/effects.tsv")
orders = [
    "0102_Blood_06",
    "0202_Colon_07",
    "0601_Skin_11",
    "0601_Skin_02",
    "0602_Skin_08",
    "0901_Blood_11",
    "0301_PBMC_02",
    "0201_Ileum_06",
]
for i, k in enumerate(orders):
    v = ef[ef.module.eq(k) & ~ef.split.eq("discovery")].sort_values("effect")
    a.scatter(
        v.effect,
        i + np.linspace(-0.21, 0.21, len(v)),
        s=16,
        c=[BLUE if m == "array" else RED for m in v.assay],
        edgecolor="white",
        lw=0.28,
    )
labs = ["RTP4", "DUOXA2", "OAS2-P", "GJB2", "OAS2-D", "CCNA2", "GPR84", "CCNB1"]
a.set_yticks(range(8), labs)
a.set_ylim(7.52, -1.55)
simpl(a, ("left",))
a.set_xlabel("Difference (SD)")
line(a, True)
legend(a, ["Array", "RNA"], [BLUE, RED], "upper center", 2)
a = p.panel("K", (62, 186, 63, 61), "Bulk gene overlap", (19, 9, 3, 16))
br = prior("bridges.tsv")
m = (
    br.assign(hit=br.overlap.where(br.q < 0.05))
    .pivot(index="module", columns="signature", values="hit")
    .reindex(index=orders, columns=["T_IFN", "M_IFN", "E_DUOX", "M_IL6", "T_cycle"])
)
m.columns = ["T IFN", "M IFN", "DUOX", "IL6", "Cycle"]
m.index = labs
grid(a, m, [0, 18], seq, True)
a = p.panel("L", (125, 186, 58, 61), "Donor reconstruction", (15, 9, 5, 13))
v = prior("variance.tsv")
z = v.pivot(index="p", columns="model", values="R2")[["Design", "Mix", "State"]]
for k, r in z.iterrows():
    a.plot(np.arange(3), r.values, "-o", c=TEAL if "ileum" in k else BLUE, alpha=0.81)
a.set(
    xticks=[0, 1, 2],
    xticklabels=["Base", "Mix", "State"],
    ylabel="Held-out R²",
    xlim=(-0.23, 2.24),
    ylim=(-1, 1.13),
)
line(a)
legend(a, ["Blood", "Ileum"], [BLUE, TEAL], "lower right", 1)
old = prior("viz/F3_panels.tsv").set_index("panel")


def borrow(k):
    v = old.loc["F3" + k]
    return v.source, go + v.data, v.legend


details(
    p,
    [
        borrow("A"),
        borrow("B"),
        borrow("D"),
        (
            "SLE blood",
            "coupled_donors.tsv",
            "Matched T and myeloid IFN scores after removing the 15 common genes. Residuals in D and E are standardized after adjustment for diagnosis, available covariates, both RNA depths and both lineage proportions. Each point represents one donor.",
        ),
        (
            "CD ileum",
            "coupled_donors.tsv",
            "Chemokine and DUOX program residuals with shared genes removed, in 246 donors. Correlation measures covariation across donors without identifying a signaling direction.",
        ),
        (
            "Matched donors",
            "coupled.tsv",
            "Partial correlations for the T and myeloid IFN programs with nonoverlapping genes. Intervals use a Fisher transform adjusted for design rank. Red indicates BH q < 0.05 across 59 comparisons. CD 1 and 2 correspond to Fig. 2F.",
        ),
        (
            "Cortical nuclei",
            "brain.tsv",
            "Alzheimer disease (AD) versus shared reference in the joint AD and Parkinson disease model adjusted for age, age squared and sex. Color indicates difference in SD. Black dots indicate BH q < 0.05. Signature names describe gene lists and do not assign cell identity.",
        ),
        (
            "Cortical nuclei",
            "lipid.tsv",
            "Fourteen genes of the microglial lipid signature. The model also adjusts for log RNA depth and log number of nuclei. Points are standardized case differences with HC3 95% intervals. Red indicates BH q < 0.05 for single genes and aggregate scores across lineages.",
        ),
        (
            "Cortical nuclei",
            "brain.tsv",
            "Microglial lipid score differences with HC3 95% intervals. The base model follows G. Depth adds both covariates used in H. Age subsets overlap. The full model contains 381 AD, 225 reference and 14 Parkinson disease donor codes.",
        ),
        borrow("J"),
        borrow("K"),
        borrow("L"),
    ],
)
