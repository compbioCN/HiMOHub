from art import *

p = Page("F8", 246)
rows = []


def put(letter, z, unit, key, n="people"):
    for t, b in z.iterrows():
        name = t if isinstance(t, str) else " / ".join(t)
        assert np.isfinite(b.get(n))
        rows.append(
            dict(
                panel=letter,
                comparison=name,
                units=unit,
                people=int(b[n]),
                beta=b.beta,
                lo=b.lo,
                hi=b.hi,
                p=b.p,
                q=b.q,
                source=key,
            )
        )


d, x, y, u, v = pd.read_pickle(HERE / "select26/private/paired.pkl")
z = v - u
direct = data("Select26_paired").query('program=="Adhesion" and model=="Paired"').set_index("term")
for i, (key, tag, label, col) in enumerate(
    [("CA4", "A", "CA4+ capillaries", PURPLE), ("Venous", "B", "Venous endothelium", TEAL)]
):
    a = p.panel(tag, (i * 58, 0, 58, 58), label, (14, 14, 4, 13))
    stat = direct.loc[key + "–IgG"]
    points = z[[key + " | Adhesion", "IgG"]]
    assert abs(stat.beta - points.corr().iloc[0, 1]) < 1e-6
    scatter(a, points, col, "Adhesion change", "IgG change (pp)", stat.q)
    a.set_xlim(-4.3, 4.3)
    a.set_ylim(-52, 40)
    a.set_xticks([-4, -2, 0, 2, 4])
    put(tag, direct.loc[[key + "–IgG"]], "r", "Select26_paired")
a = p.panel("C", (116, 0, 67, 58), "Endothelial selectivity", (23, 14, 4, 13))
sel = ["IgG difference", "IL1B difference", "Interaction"]
t = direct.loc[sel]
forest(a, t, ["IgG", "IL1B", "Interaction"], [PURPLE, TEAL, BLUE], "Difference in r", emph=(2,))
note(a, "Interaction " + qlab(t.q.iloc[-1]), y=1.04)
put("C", t, "delta r", "Select26_paired")
a = p.panel("D", (0, 58, 58, 65), "Recovery axes", (23, 16, 4, 14))
terms = ["Inflammatory decline", "Matrix shift"]
y = data("loadings").query("excluded=='Full'").rename(columns={"weight": "beta"})
mat(
    p,
    a,
    y,
    "score",
    "axis",
    common,
    terms,
    ["Adhesion", "Junctions", "Myeloid", "Plasma", "IFN", "CXCL9/10", "Collagen", "Fibroblast"],
    ["Decline", "Matrix"],
    (25, 65, 25, 2.4),
    "Weight",
    lim=0.6,
    angle=0,
    dot=False,
)
a = p.panel("E", (58, 58, 61, 65), "Intestinal histology", (13, 14, 5, 17))
w = pd.read_pickle(Q / "bowel.pkl").query("study=='GSE282122'").copy()
w["donor"] = w.pid.str.replace("GSE282122_", "")
_, m = pd.read_pickle(HERE / "core24/private/link.pkl")
b = (
    w.merge(m[["donor", "site", "Hist", "Nancy"]], on=["donor", "site"], validate="1:1")
    .groupby("pid")[["change Matrix shift", "Hist", "Nancy"]]
    .mean()
    .dropna()
)
m1 = (
    data("gut_patient")
    .query("readout=='Hist' and measure=='Matrix shift' and exposure=='Change'")
    .set_index("measure")
)
for j, (label, color) in enumerate([(">1", RED), ("≤1", TEAL)]):
    r = b.loc[b.Hist.eq(j), "change Matrix shift"]
    a.scatter(
        np.random.default_rng(91 + j).uniform(j - 0.17, j + 0.17, len(r)),
        r,
        s=15,
        c=color,
        lw=0.3,
        ec="white",
    )
    a.plot([j - 0.22, j + 0.22], [r.median()] * 2, c="k", lw=1.4)
    a.text(
        j, -0.105, label + " (" + str(len(r)) + ")", ha="center", transform=a.get_xaxis_transform()
    )
assert (
    len(b) == 33
    and abs(b.Hist.rank().corr(b["change Matrix shift"].rank()) - m1.beta.iloc[0]) < 1e-7
)
a.set_xticks([])
a.set_xlim(-0.48, 1.48)
a.set_xlabel("Nancy index", labelpad=15)
a.set_ylabel("Matrix shift")
note(a, "r = 0.55, " + qlab(m1.q.iloc[0]))
put("E", m1, "rank r", "Axis26_gut_patient")
a = p.panel("F", (119, 58, 64, 65), "Local resolution", (20, 14, 4, 13))
s = (
    data("gut_resolution")
    .query('study=="All" and model=="Baseline adjusted"')
    .set_index("axis")
    .loc[terms + ["Keratin decline", "Barrier change", "Gland", "Injury"]]
)
forest(
    a,
    s,
    ["Decline", "Matrix", "Keratin", "Barrier", "Gland", "Injury"],
    [BLUE, RED, PURPLE, TEAL, GOLD, RED],
    "Adjusted difference",
)
note(a, "224 segments, 152 people")
put("F", s, "score units", "Axis26_gut_resolution")
a = p.panel("G", (0, 123, 61, 61), "Intestinal defense RNA", (20, 13, 5, 14))
q = (
    data("cross_switch")
    .query('gene=="Defense" and cohort=="IBD IN"')
    .set_index("source")
    .loc[["All", "MonoMac", "Epithelial", "Others"]]
)
forest(
    a,
    q,
    ["Tissue", "Myeloid", "Epithelial", "Others"],
    [BLUE, TEAL, PURPLE, GOLD],
    "Decline (CP10k)",
    emph=(0,),
)
note(a, "31 sites, 16 people")
put("G", q, "CP10k", "Axis26_cross_switch")
a = p.panel("H", (61, 123, 60, 61), "Skin at weeks 12–16", (13, 14, 4, 14))
x = (
    data("Skin26_programs")
    .query('scope=="All" and arm=="Active"')
    .set_index(["feature", "endpoint"])
)
for i, (f, nm, col) in enumerate(
    zip(
        ["Epidermal defense", "Reactive keratins", "Proliferation"],
        ["Defense", "KRT", "Cycle"],
        [RED, PURPLE, TEAL],
    )
):
    z = x.loc[f].loc[["Baseline", "Follow-up"]]
    xx = np.arange(2) + (i - 1) * 0.08
    a.plot(xx, z.beta, color=col, label=nm, marker="o")
    for j, t in enumerate(z.itertuples()):
        a.plot([xx[j]] * 2, [t.lo, t.hi], color=col, lw=1)
    put("H", z.assign(feature=f).set_index("feature", append=True), "SD", "Skin26_programs")
a.axhline(0, c="black", ls=":", lw=0.6)
a.set_ylim(-0.3, 1.45)
a.set_xlim(-0.32, 1.32)
a.set_xticks([0, 1], ["Baseline", "Follow-up"])
a.set_ylabel("Skin gap (SD)")
a.legend(
    loc="lower center",
    bbox_to_anchor=(0.41, 1),
    ncol=3,
    columnspacing=0.4,
    handlelength=0.65,
    borderaxespad=0,
    handletextpad=0.16,
)
a = p.panel("I", (121, 123, 62, 61), "Airway at week 1", (21, 13, 5, 14))
t = (
    data("Air26_trajectories")
    .query("contrast=='Treatment contrast'")
    .set_index("feature")
    .loc[["Type 2 trio", "External axis", "Goblet secretion", "Basal keratins"]]
)
forest(
    a,
    t,
    ["Type 2", "Asthma", "Goblet", "Basal KRT"],
    [RED, BLUE, TEAL, PURPLE],
    "Active − placebo (SD)",
)
note(a, "32 people")
put("I", t.assign(n=t.n1 + t.n2), "SD", "Air26_trajectories", "n")
a = p.panel("J", (0, 184, 63, 62), "RNA score transfer", (26, 9, 5, 14))
z = (
    data("cross_transfer")
    .query('family=="Transfer"')
    .set_index(["origin", "target"])
    .loc[
        [
            ("Gut", "Skin"),
            ("Skin", "Gut"),
            ("Gut", "Airway"),
            ("Airway", "Gut"),
            ("Airway", "Skin"),
            ("Skin", "Airway"),
        ]
    ]
)
forest(
    a,
    z,
    [" → ".join(i) for i in z.index],
    [BLUE, PURPLE, BLUE, TEAL, TEAL, PURPLE],
    "Score difference",
)
put("J", z, "score units", "Axis26_cross_transfer")
for i, (organ, tag, term) in enumerate([("Gut", "K", "Gland"), ("Skin", "L", "Defense")]):
    a = p.panel(tag, (63 + 60 * i, 184, 60, 62), organ + " residual RNA", (18, 14, 5, 14))
    z = data("cross_adjusted").query("tissue==@organ").set_index(["marker", "condition"])
    extra = "Axes and injury" if i == 0 else "Axes and keratins"
    zz = z.loc[
        [("transfer", k) for k in ["Observed", "Axes", extra]]
        + [(term, k) for k in ["Observed", "Axes", extra]]
    ]
    forest(a, zz, ["Basic", "Axes", "Full"] * 2, [BLUE] * 3 + [RED] * 3, "Score difference")
    a.axhline(2.5, c="black", ls=":", lw=0.6)
    for lab, c in [("Transfer", BLUE), (term, RED)]:
        a.plot([], [], marker="o", c=c, ls="None", label=lab)
    a.legend(
        loc="lower center",
        bbox_to_anchor=(0.36, 1),
        ncol=2,
        columnspacing=0.55,
        handlelength=0.6,
        borderaxespad=0,
    )
    put(tag, zz, "score units", "Axis26_cross_adjusted")
pd.DataFrame(rows).to_csv(O / "Axis26_focus.tsv", sep="\t", index=False, float_format="%.10g")
done(p)
