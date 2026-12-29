from art import *

p = Page("S74", 246)
ax1, ax2 = "Inflammatory decline", "Matrix shift"
terms = [ax1, ax2, "Keratin decline", "Barrier change"]
tls = ["Decline", "Matrix", "Keratin", "Barrier"]
col = [BLUE, RED, PURPLE, TEAL]
a = p.panel("A", (0, 0, 58, 62), "Program covariance", (14, 12, 4, 13))
d = data("dimensions")
a.plot(d["rank"], 100 * d.variance, "o-", c=BLUE, label="Observed")
a.plot(d["rank"], 100 * d.null95, "o--", c=RED, label="Null 95th")
a.legend(handlelength=1, loc="upper right")
a.set_xlabel("Component")
a.set_ylabel("Variance (%)")
a.set_xticks([1, 2, 4, 6, 8])
a.set_ylim(0, 39)
for t in (1, 2):
    a.text(t, d.variance[t - 1] * 100 + 1, "*", ha="center", weight="bold")
a = p.panel("B", (58, 0, 76, 62), "Loadings by held-out organ", (24, 20, 4, 14))
z = data("loadings").query("excluded in ['Full','Skin','Joint','Gut']").copy()
z["tag"] = z.axis + z.excluded
mat(
    p,
    a,
    z.rename(columns={"weight": "beta"}),
    "score",
    "tag",
    common,
    [s + t for s in terms[:2] for t in ["Full", "Skin", "Joint", "Gut"]],
    ["Adhesion", "Junctions", "Myeloid", "Plasma", "IFN", "CXCL9/10", "Collagen", "Fibroblast"],
    ["All", "Skin", "Joint", "Gut"] * 2,
    (98, 7, 24, 2.4),
    "Weight",
    lim=0.6,
    dot=False,
)
a.text(0.25, 1.04, "Decline", ha="center", transform=a.transAxes)
a.text(0.75, 1.04, "Matrix", ha="center", transform=a.transAxes)
a.axvline(3.5, c="white", lw=1.6)
a = p.panel("C", (134, 0, 49, 62), "Held-out variance", (13, 9, 2, 16))
v = (
    data("variance")
    .pivot(index="study", columns="axis", values="heldout_variance")
    .loc[:, terms[:2]]
)
w = data("variance").drop_duplicates("study").set_index("study").reindex(v.index)
for i, (nm, t) in enumerate([("Decline", v[ax1]), ("Matrix", v[ax2]), ("Both", v.sum(axis=1))]):
    a.scatter(
        i + np.linspace(-0.22, 0.22, 15),
        t * 100,
        s=13,
        fc=w.tissue.map(colors),
        ec="white",
        lw=0.15,
    )
    a.plot([i - 0.29, i + 0.29], [t.mean() * 100] * 2, "k-", lw=1.5)
a.set_xticks(
    range(3), ["Decline", "Matrix", "Both"], rotation=38, ha="right", rotation_mode="anchor"
)
a.set_ylim(0, 90)
a.set_ylabel("Variance (%)")
weights, proj = pd.read_pickle(Q / "model.pkl")
for i, (t, label, n) in enumerate(zip(org, ["Skin", "Synovium", "Intestine"], [190, 104, 117])):
    a = p.panel("DEF"[i], (61 * i, 62, 61, 55), label + " (n = " + str(n) + ")", (13, 9, 5, 14))
    c = [
        h[2] for (k, g), h in proj.items() if g == "Active" and "GSE" + k in w.index[w.tissue.eq(t)]
    ]
    y = pd.concat(c)
    assert len(y) == n
    a.axvline(0, c="k", lw=0.5, ls=":")
    a.axhline(0, c="k", lw=0.5, ls=":")
    a.scatter(y[ax1], y[ax2], c=colors[t], s=12, alpha=0.65, lw=0.1)
    a.scatter(
        [f[ax1].mean() for f in c],
        [f[ax2].mean() for f in c],
        s=20,
        c="k",
        marker="D",
        lw=0.4,
        ec="white",
    )
    a.set_xlabel("Inflammatory decline")
    a.set_ylabel("Matrix shift")
    a.set_xlim(-10, 10)
    a.set_ylim(-6, 8)
    assert y[ax1].abs().max() < 10 and y[ax2].max() < 8 and y[ax2].min() > -6, y.iloc[:, :2].agg(
        ["min", "max"]
    )
a = p.panel("G", (0, 117, 65, 78), "Changes during therapy", (23, 14, 5, 13))
t = data("changes").query("arm=='Active'")
order = t.study.unique().tolist()
for i, k in enumerate(terms[:2]):
    z = t[t.axis == k].set_index("study").loc[order]
    for j, b in enumerate(z.itertuples()):
        y = j + (i - 0.5) * 0.38
        a.plot([b.lo, b.hi], [y, y], c=col[i], lw=0.85)
        a.plot(
            b.beta,
            y,
            "o",
            mec=col[i],
            mfc=col[i] if b.q < 0.05 else "white",
            ms=3,
            label=tls[i] if not j else None,
        )
a.axvline(0, c="k", lw=0.6, ls=":")
a.set_yticks(range(len(order)), order)
a.set_ylim(14.6, -0.6)
a.tick_params(axis="y", length=0)
a.spines.left.set_visible(False)
a.xaxis.set_major_locator(MaxNLocator(nbins=4))
a.set_xlabel("Score change")
a.legend(
    ncol=2,
    loc="lower center",
    bbox_to_anchor=(0.35, 1),
    columnspacing=0.6,
    handlelength=0.7,
    borderaxespad=0,
)
for j in [6.5, 11.5]:
    a.axhline(j, color="#A2B7C2", lw=0.6)
a = p.panel("H", (65, 117, 71, 78), "Other RNA programs", (26, 17, 4, 17))
z = data("pooled").query("family=='Independent RNA' and region=='All'")
m = [
    "Pan-immune",
    "Myeloid stress",
    "Cytotoxic",
    "Complement",
    "Mediators",
    "Remodelling",
    "Stromal identity",
    "Repair",
    "Enterocyte",
    "Injury",
]
mat(
    p,
    a,
    z,
    "measure",
    "axis",
    m,
    terms,
    [
        "Leukocytes",
        "Myeloid stress",
        "Cytotoxicity",
        "C1q",
        "Mediators",
        "MMPs",
        "Stroma",
        "EGFR ligands",
        "Enterocytes",
        "Injury",
    ],
    tls,
    (95, 124, 30, 2.4),
    "r",
    sep=[4, 8],
)
a = p.panel("I", (136, 117, 47, 78), "Trial differences", (16, 14, 4, 14))
z = data("treatment").loc[lambda t: t.axis.isin(terms[:2])]
names = z.study.unique().tolist()
bysite(
    a,
    [s[3:] for s in names],
    [(lab, z[z.axis == t].set_index("study").loc[names]) for t, lab in zip(terms, tls[:2])],
    1,
    col[:2],
    "Active − placebo",
)
a = p.panel("J", (0, 195, 61, 51), "Pooled changes", (17, 9, 4, 13))
a1 = p.panel("K", (61, 195, 61, 51), "Active vs placebo", (17, 9, 4, 13))
a2 = p.panel("L", (122, 195, 61, 51), "Clinical improvement", (17, 9, 4, 13))
for b, name, unit in zip(
    [a, a1, a2], ["Change", "Trial", "Activity"], ["Score change", "Difference", "Spearman r"]
):
    z = data("pooled").query('region=="All" and family==@name').set_index("axis").loc[terms]
    forest(b, z, tls, col, unit)
done(p)
