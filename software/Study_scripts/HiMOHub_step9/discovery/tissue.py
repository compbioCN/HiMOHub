from programs import *
from contrasts import scores

A = df("abundance.tsv")
SX = df("sensitivity.tsv")


def f3():
    p = Page("F3", 246)
    a = p.panel("A", (0, 0, 65, 61), "Lineage share (pp)", (16, 11, 3, 17))
    Z = (
        A[(A.denominator == "prop") & A.p.isin(blood)]
        .pivot(index="p", columns="cluster", values="beta")
        .reindex(index=blood, columns=["T", "NK", "B", "MonoMac", "DC", "Plasma"])
    )
    Z.index = bloodlab
    grid(a, Z, [-17, 17])
    key(p, (42, 2, 19, 1.7), cmap, [-17, 17], [-15, 0, 15])
    a = p.panel("B", (65, 0, 58, 61), "Within SLE subtypes", (15, 10, 4, 13))
    u = df("paired_endpoints.tsv")
    u = u[u.p == blood[0]]
    line(a, True)
    a.scatter(
        u.change,
        u.beta,
        s=18,
        c=[PURPLE if k == "T" else BLUE for k in u.lineage],
        edgecolor="white",
        lw=0.35,
    )
    for lab, xt, yt in [("T.02", -21, 1.17), ("MonoMac.07", 27, 1.22), ("MonoMac.01", -15, 1.63)]:
        val = u[u.cluster == lab].iloc[0]
        a.annotate(
            lab.replace("MonoMac", "M"),
            (val.change, val.beta),
            xytext=(xt, yt),
            ha="center",
            va="center",
            size=9,
            arrowprops=dict(arrowstyle="-", lw=0.55, color="black", shrinkA=1, shrinkB=2.8),
        )
    a.set(
        xlabel="Share change (pp)",
        ylabel="IFN change (SD)",
        xlim=(-28, 36),
        ylim=(0.43, 2.02),
        xticks=[-20, 0, 20],
    )
    legend(a, ["T", "M"], [PURPLE, BLUE], "lower right", 2)
    a = p.panel("C", (123, 0, 60, 61), "Ileal epithelium", (13, 10, 3, 13))
    h = eligible(scores())
    h = h[(h.p == "0e5c75_ileum") & (h.cluster == "Epithelial")]
    box(
        a,
        [
            h[h.dx == "Ref"].E_DUOX,
            h[(h.dx != "Ref") & (h.inflammation == "uninflamed")].E_DUOX,
            h[(h.dx != "Ref") & (h.inflammation == "inflamed")].E_DUOX,
        ],
        ["Ref.", "CD−", "CD+"],
        [BLUE, TEAL, RED],
        "DUOX score",
    )
    write(h[["sid", "dx", "inflammation", "dn", "E_DUOX"]], "viz/ileal.tsv")
    a = p.panel("D", (0, 61, 68, 63), "RNA decomposition", (18, 11, 5, 13))
    v = df("decomposition.tsv")
    rr = []
    for i, (pp, lin) in enumerate(
        [(blood[0], "T"), (blood[0], "MonoMac"), ("0e5c75_ileum", "Epithelial")]
    ):
        r = v[(v.p == pp) & (v.lineage == lin)].set_index("term").loc[["Mix", "State", "Total"]]
        rr.extend(values(r) / 1000)
    fit(
        a,
        ["T", "", "", "M", "", "", "E", "", ""],
        rr,
        [PURPLE, TEAL, BLUE] * 3,
        "Change (10³ CPM)",
        3.6,
    )
    a.set_yticks([1, 4, 7], ["T", "M", "E"])
    a.set_xticks([0, 3, 6])
    legend(
        a,
        ["Mix", "State", "Total"],
        [PURPLE, TEAL, BLUE],
        "upper left",
        3,
        bbox_to_anchor=(-0.29, 1.18),
    )
    a = p.panel("E", (68, 61, 54, 63), "Glial abundance", (16, 10, 4, 13))
    u = A[
        A.p.eq("37a17b_cortex")
        & A.denominator.eq("prop")
        & A.cluster.isin(["Microglia", "Astrocyte"])
    ].sort_values(["cluster", "dx"])
    fit(a, ["AD A", "PD A", "AD G", "PD G"], values(u), [PAL[3], PAL[3], TEAL, TEAL], "Change (pp)")
    a = p.panel("F", (122, 61, 61, 63), "SLE blood donors", (14, 10, 5, 13))
    y = df("viz/218acb_blood__01.02_res.tsv")
    for k, co in [("Ref", BLUE), ("01.02", RED)]:
        w = y[y.dx == k]
        a.scatter(w.T_res, w.M_res, s=7, c=co, alpha=0.72, lw=0)
    a.set(xlabel="T cell residual", ylabel="Myeloid residual")
    a.text(0.06, 0.89, "r = 0.80", transform=a.transAxes)
    legend(a, ["Ref.", "SLE"], [BLUE, RED], "lower right", 2)
    a = p.panel("G", (0, 124, 58, 60), "Disjoint IFN sets", (16, 10, 5, 12))
    v = df("coupling.tsv")
    for j, key0 in enumerate(["top30", "disjoint"]):
        t = at(v[v.type == key0], blood)
        a.scatter(t.r, np.arange(6) + j * 0.24, s=21, color=[PAL[1], BLUE][j])
    a.set_yticks(np.arange(6) + 0.12, bloodlab)
    a.set(xlim=(-0.04, 1.04), ylim=(5.7, -1.45), xticks=[0, 0.5, 1], xlabel="Partial correlation")
    legend(a, ["Full", "Unique"], [PAL[1], BLUE], "upper center", 2)
    simpl(a, ("left",))
    a = p.panel("H", (58, 124, 62, 60), "Interaction with disease", (16, 10, 5, 12))
    t = at(v[v.type == "disjoint"], blood)
    fit(a, bloodlab, values(t), PURPLE, "Slope difference")
    a = p.panel("I", (120, 124, 63, 60), "Bulk replication", (27, 9, 3, 4))
    r = df("../evaluation/bulk/tests.tsv")
    r = r[r.q_two < 0.05].groupby(["disease_id", "tissue"]).size()
    ny = [
        "SLE blood",
        "SLE PBMC",
        "CD ileum",
        "UC blood",
        "UC colon",
        "Asthma",
        "PsO skin",
        "AD skin",
        "Sepsis",
    ]
    hbar(a, ny, r.values, colors=[BLUE, BLUE, RED, RED, RED, TEAL, PURPLE, PURPLE, GOLD])
    a = p.panel("J", (0, 184, 61, 62), "Held-out studies", (18, 10, 4, 13))
    ef = df("../evaluation/bulk/effects.tsv")
    orders = ["0102_Blood_06", "0202_Colon_07", "0601_Skin_11", "0601_Skin_02"]
    for i, k in enumerate(orders):
        v = ef[ef.module.eq(k) & ~ef.split.eq("discovery")].sort_values("effect")
        a.scatter(
            v.effect,
            i + np.linspace(-0.23, 0.23, len(v)),
            s=18,
            c=[BLUE if m == "array" else RED for m in v.assay],
            edgecolor="white",
            lw=0.3,
        )
    a.set_yticks(range(4), ["RTP4", "DUOXA2", "OAS2", "GJB2"])
    a.set_ylim(3.52, -1.25)
    simpl(a, ("left",))
    a.set_xlabel("Difference (SD)")
    line(a, True)
    legend(a, ["Array", "RNA"], [BLUE, RED], "upper center", 2)
    a = p.panel("K", (61, 184, 66, 62), "Bulk gene overlap", (20, 10, 3, 15))
    br = df("bridges.tsv")
    m = (
        br.assign(hit=br.overlap.where(br.q < 0.05))
        .pivot(index="module", columns="signature", values="hit")
        .reindex(
            index=orders + ["0602_Skin_08", "0901_Blood_11", "0301_PBMC_02", "0201_Ileum_06"],
            columns=["T_IFN", "M_IFN", "E_DUOX", "M_IL6", "T_cycle"],
        )
    )
    m.columns = ["T IFN", "M IFN", "DUOX", "IL6", "Cycle"]
    m.index = ["RTP4", "DUOXA2", "OAS2-P", "GJB2", "OAS2-D", "CCNA2", "GPR84", "CCNB1"]
    grid(a, m, [0, 18], seq, True)
    a = p.panel("L", (127, 184, 56, 62), "Held-out variance", (14, 10, 5, 14))
    v = df("variance.tsv")
    z = v.pivot(index="p", columns="model", values="R2")[["Design", "Mix", "State"]]
    for k, r in z.iterrows():
        a.plot(np.arange(3), r.values, "-o", c=TEAL if "ileum" in k else BLUE, alpha=0.81)
    a.set_xticks([0, 1, 2], ["Base", "Mix", "State"])
    a.set_ylabel("Out-of-fold R²")
    a.set_ylim(-1.12, 1.2)
    a.set_yticks([-1, 0, 1])
    line(a)
    legend(a, ["Blood", "Ileum"], [BLUE, TEAL], "lower right")
    details(
        p,
        [
            (
                "Blood models",
                "abundance.tsv",
                "Adjusted case minus reference differences in captured lineage share, in percentage points (pp), using all named profiles per donor as the denominator. White denotes an unavailable comparison. RA numbering follows Fig. 2.",
            ),
            (
                "SLE blood",
                "paired_endpoints.tsv",
                "Each dot shows a subtype in SLE blood. Its parent-relative frequency and its IFN score were tested in exactly the same donors, with at least 100 parent and 20 subtype profiles. M denotes monocytes and macrophages.",
            ),
            (
                "IBDverse",
                "viz/ileal.tsv",
                "Ileal epithelial program in reference donors and patients with Crohn disease without (CD−) or with (CD+) local inflammation. Donors are independently plotted. Boxes give median and quartiles with 1.5 IQR whiskers.",
            ),
            (
                "Donor decomposition",
                "decomposition.tsv",
                "Difference in the summed 30-gene count fraction per million, with equal weight per donor. T and M are SLE blood IFN scores on a linear scale. E represents ileal epithelium in CD. Symmetric decomposition separates changes in subtype RNA shares from within-subtype rates. Intervals are percentiles from 1,000 donor bootstraps, without covariate adjustment.",
            ),
            (
                "Cortex",
                "abundance.tsv",
                "Proportion of captured cortical nuclei in astrocytes (A) or microglia (G) in Alzheimer or Parkinson disease versus shared controls. Separate age and sex adjusted estimates with 95% HC3 intervals.",
            ),
            (
                "SLE blood",
                "viz/218acb_blood__01.02_res.tsv",
                "Standardized donor residuals for T and myeloid IFN scores after removing all 15 shared genes and regressing out diagnosis, design variables and log library depths. Each score contains 15 unique genes.",
            ),
            (
                "Matched blood",
                "coupling.tsv",
                "Donor-level partial Pearson correlations for the full scores and the disjoint scores in F. The six datasets contain different numbers of evaluable donors.",
            ),
            (
                "Matched blood",
                "coupling.tsv",
                "Case by T score interaction for the disjoint myeloid score. Intervals use HC3 variance. No blood interaction met the adjusted threshold across tested contrasts.",
            ),
            (
                "Bulk models",
                "../evaluation/bulk/tests.tsv",
                "Counts of modules with directional support in at least two other source groups at BH q below 0.05 across 442 modules. Asthma used PBMC. AD skin denotes atopic dermatitis.",
            ),
            (
                "Bulk models",
                "../evaluation/bulk/effects.tsv",
                "Fixed module scores in held-out datasets with at least 80% measured genes. Labels denote the leading gene of the SLE blood, UC colon and two psoriasis skin modules. Dots are study-specific SD differences.",
            ),
            (
                "Bulk and atlas",
                "bridges.tsv",
                "Shared genes between selected replicated bulk modules and five cell programs. Entries shown at BH q below 0.05 across all 266 comparisons using 10,000 expression-matched draws. OAS2-P and OAS2-D indicate psoriasis and atopic dermatitis, respectively.",
            ),
            (
                "Disjoint reconstruction",
                "variance.tsv",
                "Within-study fivefold reconstruction of a donor aggregate score for a tissue-derived module. The baseline includes design and sample depth. Mix adds lineage frequency. State adds the lineage program after removing all genes of the target module. Each line is one dataset. The fixed program lists were learned before this diagnostic. This is internal reconstruction, not external prediction.",
            ),
        ],
    )


if __name__ == "__main__":
    f3()
