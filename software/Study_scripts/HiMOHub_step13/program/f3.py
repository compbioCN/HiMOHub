from art import *


def intervals(x):
    z = x.copy()
    z["beta"] = z.rho
    se = 1 / np.sqrt(z.df0 - 1)
    z["lo"] = np.tanh(np.arctanh(z.beta) - 1.96 * se)
    z["hi"] = np.tanh(np.arctanh(z.beta) + 1.96 * se)
    return z


def plot():
    f = Sheet("F3")
    p = f.panel
    links = df("cross_network")
    n = df("network")
    a = p(
        (0, 0, 69, 64),
        "IFN network, q < 0.05",
        "cross_network",
        "The IFI44L community from weighted modularity analysis. All edges pass same-direction replication across at least two diagnoses and source groups, with BH adjustment across 4,392 tests. Lines scale with the median partial correlation. Blue nodes denote PF004, red denotes PF006 in T cells and violet denotes PF014 in myeloid cells. Scores on each edge use disjoint genes. M denotes monocytes and macrophages, Epi denotes epithelium. The five central immune lineages form a complete subgraph.",
        (1, 8, 1, 1),
    )
    a.axis("off")
    a.set(xlim=(0, 1), ylim=(0, 1))
    xy = {
        "B_PF004": (0.32, 0.59),
        "MonoMac_PF004": (0.48, 0.74),
        "NK_PF004": (0.69, 0.55),
        "DC_PF004": (0.56, 0.29),
        "T_PF004": (0.34, 0.28),
        "Epithelial_PF004": (0.17, 0.095),
        "Plasma_PF004": (0.17, 0.85),
        "T_PF006": (0.81, 0.32),
        "MonoMac_PF014": (0.11, 0.56),
    }
    tags = [
        ("B", 0, 0.09),
        ("M", 0, 0.09),
        ("NK", 0.11, 0.015),
        ("DC", 0, -0.10),
        ("T", -0.087, 0.022),
        ("Epi", -0.10, 0),
        ("Plasma", 0, 0.10),
        ("T TOP2A", 0.04, -0.10),
        ("M COL1A2", 0.052, -0.112),
    ]
    community = df("communities")
    members = set(
        community.loc[
            community.module == community.set_index("node").loc["T_PF004", "module"], "node"
        ]
    )
    assert set(xy) == members
    for e in links.query("q<.05").itertuples():
        i, j = e.edge.split("__")
        if {i, j} <= members:
            a.plot(
                *zip(xy[i], xy[j]),
                color=RED if "PF006" in e.edge else PURPLE if "PF014" in e.edge else BLUE,
                lw=3.2 * e.median,
                alpha=0.68,
            )
    for (k, (x, y)), (lab, h, v) in zip(xy.items(), tags):
        a.scatter(
            x,
            y,
            s=152,
            ec="white",
            lw=1.2,
            c=RED if k == "T_PF006" else PURPLE if k == "MonoMac_PF014" else BLUE,
            zorder=5,
        )
        mark(
            a,
            x + h,
            y + v,
            lab,
            "center",
            "center",
            bbox=dict(facecolor="white", ec="none", pad=0.05),
            zorder=6,
        )
    z = intervals(n.query('edge=="MonoMac_PF004__T_PF004"')).sort_values("rho", ascending=False)
    a = p(
        (69, 0, 56, 64),
        "Myeloid and T IFN",
        "network",
        "Split PF004 scores were calculated on alternating ranks of the family gene list. The study with the most paired donors represents each source group. Donor partial correlations adjust for diagnosis, depth and fraction of both lineages, and available batch, sex and age. Bars are Fisher 95% intervals. P values are two-sided. The median r was 0.713 across nine source groups. The cross-diagnosis q was 1.16 × 10−16. Blood is red and tissue blue.",
        (16, 12, 2.2, 11),
    )
    forest(
        a,
        z,
        z.p.map(nick),
        "Partial r",
        [RED if k == "blood" else BLUE for k in z.tissue],
        (-0.48, 1.05),
        stat="pval",
    )
    edges = [
        "OPC_PF021__Oligodendrocyte_PF021",
        "Astrocyte_PF021__OPC_PF021",
        "Astrocyte_PF021__Oligodendrocyte_PF021",
        "Endothelial_PF004__OPC_PF021",
    ]
    labels = ["OPC–OL", "Ast–OPC", "Ast–OL", "EC–OPC"]
    z = intervals(n[n.edge.isin(edges)])
    z["cat"] = z.edge.map(dict(zip(edges, labels)))
    z["group"] = z.p.map(nick)
    z["q"] = z.qval
    a = p(
        (125, 0, 58, 64),
        "Cortical programs",
        "network",
        "The GADD45B program was positively correlated between oligodendrocytes (OL), precursors (OPC) and astrocytes (Ast). The endothelial (EC) IFI44L to OPC GADD45B correlation was negative in both cortical sources, with cross-diagnosis q = 0.000433. These are correlations across donors within study after adjustment for case status and available covariates. Per-source q values use all 17,690 tests. Bars show Fisher 95% intervals.",
        (16, 14, 2, 11),
    )
    pair(a, z, ["AD", "ASCVD"], labels, "Partial r")
    key(a, ["AD", "ASCVD"], delta=0.4)
    x = df("innate_cycle")
    x = x[x.left.isin(["NK", "MonoMac", "DC"]) & x.p.isin([S, L])].copy()
    x["cat"] = x.p.map({S: "SLE", L: "Sep"}) + " " + x.left.replace({"MonoMac": "M"})
    x["group"] = x.conditional
    x = intervals(x)
    a = p(
        (0, 64, 59, 62),
        "IFN and T cell cycling",
        "innate_cycle",
        "IFI44L in myeloid cells (M), NK cells and dendritic cells (DC) was linked to TOP2A activity in T cells. Base models adjust as in B. The second model adds T-cell IFI44L. Bars are Fisher 95% intervals. BH correction is across 30 comparisons per model. Sep denotes sepsis.",
        (16.5, 14, 2, 11),
    )
    pair(
        a,
        x,
        [0, 1],
        [d + " " + k for d in ["SLE", "Sep"] for k in ["M", "NK", "DC"]],
        "Partial r",
        off=0.5,
    )
    key(a, ["Base", "+ T IFN"], delta=0.49)
    a = p(
        (59, 64, 43, 62),
        "T–myeloid IFN",
        "ifn_pooled",
        "A separate IFN score pair with shared genes removed covers 790 donor codes across 13 source groups and 11 diagnoses. Dot area scales with donor count. Diamonds mark random-effects estimates with 95% intervals. The exploratory Welch test compares Fisher z by site. Diagnosis distributions differ between sites.",
        (14, 13, 3, 8),
    )
    u = df("ifn_pooled")
    ifn = df("ifn")
    teststrip(a, u.contrast_p.iloc[0])
    for j, k in enumerate([True, False]):
        x = ifn[ifn.blood == k].copy()
        r = u.iloc[j + 1]
        col = RED if k else BLUE
        a.scatter(
            j - 0.15 + rng.uniform(-0.105, 0.105, len(x)),
            x.beta,
            s=10 + 30 * x.n / max(ifn.n),
            c=col,
            alpha=0.83,
            lw=0.4,
            ec="white",
        )
        a.plot([j + 0.16] * 2, [r.lo, r.hi], lw=1.4, c="k")
        a.plot(j + 0.16, r.beta, marker="D", ms=4.4, c="k")
    a.axhline(0, c="#9cabb5", lw=0.65, zorder=-3)
    a.set(
        xticks=[0, 1],
        xticklabels=["Blood", "Tissue"],
        ylim=(-0.83, 1.05),
        xlim=(-0.5, 1.5),
        ylabel="Partial r",
    )
    edge = "MonoMac_PF001__T_PF001"
    rw = df("rewiring")
    obs = df("residuals")
    obs = obs[obs.edge == edge]
    tr = n[n.edge == edge].query("p==@S").iloc[0]
    for j, g in enumerate(["ref", "case"]):
        a = p(
            (102 + 40.5 * j, 64, 40.5, 62),
            ["Reference", "SLE"][j] + " CXCL8",
            "residuals",
            "PF001 scores in myeloid and T cells after covariate adjustment within each group. Points represent donors. Lines indicate linear fits. The P value tests the within-group partial correlation. The change in r between groups is 0.77, bootstrap 95% interval 0.54 to 1.00.",
            (12.5, 13, 2.5, 11),
        )
        h = obs[obs.group == g]
        rho = tr["r_" + g]
        df0 = tr["df_" + g] + 1
        scatter(a, h.left, h.right, np.full(len(h), j), "Myeloid", "T cell", size=7, fit=True)
        teststrip(
            a, 2 * st.t.sf(abs(rho) * np.sqrt(df0 / (1 - rho**2)), df0), extra="r = %.2f" % rho
        )
        a.set(xlim=(-2.2, 2.2), ylim=(-1.2, 1.2), xticks=[-2, 0, 2], yticks=[-1, 0, 1])
    z = df("adjusted").query('p==@S and program in ["PF001","PF004"]').copy()
    z["group"] = z.program
    z["cat"] = z.cluster.map(cl).fillna(z.cluster)
    a = p(
        (0, 126, 54, 62),
        "Mean shift in SLE",
        "adjusted",
        "Changes in lineage-specific scores for IFI44L and CXCL8 in lupus blood. Linear models adjust for depth, cell count and available covariates. Bars show HC3 95% intervals. BH q values cover the full adjusted screen.",
        (8, 14, 2, 11),
    )
    pair(a, z, ["PF004", "PF001"], ["T", "M", "B", "NK", "DC"])
    key(a, ["IFI44L", "CXCL8"], delta=0.48)
    a = p(
        (54, 126, 58, 62),
        "CXCL8 coupling",
        "rewiring",
        "All ten PF001 lineage pairs in lupus blood. Within-group partial correlations are shown for reference and lupus donors. The Fisher z test compares independent groups. BH q values cover 4,609 eligible changes. These changes are specific to this source. No individual change passed the cross-source test.",
        (13, 14, 2, 11),
    )
    v = rw[(rw.p == S) & (rw.edge.str.count("PF001") == 2)].copy()
    v["delta"] = v.r_case - v.r_ref
    v = v.sort_values("delta", ascending=False)
    assert len(v) == 10
    labs = [k.replace("_PF001", "").replace("__", "–").replace("MonoMac", "M") for k in v.edge]
    y = np.arange(len(v))
    reserve(a)
    a.hlines(y, v.r_ref, v.r_case, lw=1, color="#9eafbf")
    a.scatter(v.r_ref, y, c=BLUE, s=14)
    a.scatter(v.r_case, y, c=RED, s=14)
    a.set(yticks=y, yticklabels=labs, ylim=(9.6, -0.59), xlim=(-0.05, 1.01), xlabel="Partial r")
    a.tick_params(axis="y", length=0)
    statvec(a, v.q_d, y)
    key(a, ["Ref", "SLE"], delta=0.45)
    a = p(
        (112, 126, 71, 62),
        "Five-lineage coordination",
        "joint",
        "All six NMF families found in the five lineages. Differences between cases and references use the back-transformed mean of ten Fisher z values among complete donors. All batches included 139 cases and 94 references. Batch 4, the largest balanced comparison by minimum group size, included 20 and 36. The CXCL8 change was smaller in this batch. Bars are donor bootstrap percentile 95% intervals from 1,000 resamples. BH q covers 12 bootstrap standard-error Wald tests.",
        (17, 14, 3, 11),
    )
    v = df("joint")
    v["cat"] = v.program.map(read("families.tsv").set_index("family").lead)
    v["group"] = v.batch
    v["beta"] = v.delta
    pair(
        a,
        v,
        ["all", "batch4"],
        list(v[v.batch == "all"].sort_values("delta", ascending=False).cat),
        "Change in mean r",
    )
    key(a, ["All", "Batch 4"], delta=0.41)
    u = (
        df("abundance_deltas")
        .query('mode=="parent"')
        .sort_values("n", ascending=False, kind="stable")
    )
    v = (
        df("abundance_bridge")
        .query('mode=="excluded" and model=="adjusted"')
        .set_index("source")
        .loc[u.source]
        .reset_index()
    )
    assert u.n.sum() == 443 and np.array_equal(u.n, v.n)
    labs = [
        {
            "218acb": "SLE",
            "0e5c75": "CD",
            "GSE302": "Lung",
            "72955c": "Carotid",
            "GSE233": "233844",
            "cdabcf": "Sepsis",
            "E-GEAD": k[-3:],
            "GSE244": "244515",
        }[k.split("/")[-1][:6]]
        for k in u.project
    ]
    a = p(
        (0, 188, 67, 59),
        "IFN and IFIT1+ fractions",
        "abundance_deltas",
        "All nine sources eligible for the MonoMac.07 and T.14 abundance pair, totaling 443 unique donor codes. Within each source we reused exactly the same strata and donors as the abundance screen. The baseline partial correlation between myeloid and T cell IFI44L scores accounts for design, profile counts and depth. The second model adds both IFIT1+ subtype log odds within their parent lineages. The q column tests the change, using 2,000 donor bootstrap samples and BH across 18 tests. SLE includes 64 cases and 42 controls here under the stricter abundance filters, compared with 261 donors in B. CD includes 94 blood donors. Numeric labels denote GSE233844, E-GEAD-872, GSE244515 and E-GEAD-887.",
        (15, 14, 2, 11),
    )
    y = np.arange(len(u))
    reserve(a)
    zero(a)
    a.hlines(y, u.r_base, u.r_adjusted, lw=1, color="#9eafbf")
    a.scatter(u.r_base, y, c=BLUE, s=14)
    a.scatter(u.r_adjusted, y, c=RED, s=14)
    a.set(
        yticks=y,
        yticklabels=labs,
        ylim=(8.55, -0.56),
        xlim=(-0.27, 1.04),
        xlabel="Partial r",
        xticks=[0, 0.5, 1],
    )
    a.tick_params(axis="y", length=0)
    statvec(a, u.q, y, "q (Δr)")
    key(a, ["Base", "Adjusted"], delta=0.42)
    a = p(
        (67, 188, 58, 59),
        "Excluding IFIT1+ cells",
        "abundance_bridge",
        "Counts were summed again after removing IFIT1+ classical monocytes and IFIT1+ naive-like T cells. The two original subtype log odds remain in the model. PF004 scores use disjoint halves of the gene set. The 95% intervals are Fisher intervals and q values cover 36 source-level models. Median partial r was 0.56 and cross-source replication q was 0.000195. The scores and annotations both reflect IFN activity, so the change with adjustment is descriptive of composition dependence.",
        (14, 12, 2, 11),
    )
    forest(a, v.rename(columns={"r": "beta"}), labs, "Partial r", cs=TEAL, br=(-0.53, 1.06))
    w = dat("components.tsv.gz")
    h = w[
        (w.program == "C1Q") & (w.cluster == "MonoMac") & (w.p.isin([S, L, C, D, "9fcb0b_gingiva"]))
    ].copy()
    h["cat"] = h.p.map(nick)
    h["group"] = h.term
    a = p(
        (125, 188, 58, 59),
        "Myeloid C1Q",
        "components.tsv.gz",
        "Symmetric decomposition of donor pseudobulk case minus reference means. RNA share and within-lineage expression terms have influence-function 95% intervals. C1Q averages C1QA, C1QB and C1QC. The expression component is +8.91 CPM per gene in SLE and +87.47 in sepsis, compared with −18.20 in CD 1 ileum and −62.14 in gingiva. The latter total contrast is imprecise.",
        (14, 14, 2, 12),
    )
    pair(
        a,
        h,
        ["mix", "state"],
        ["SLE", "Sepsis", "CD 1", "CD 2", "Gingiva"],
        "Change in CPM",
        [TEAL, RED],
    )
    key(a, ["Share", "State"], [TEAL, RED], x=0, delta=0.50)
    f.save()


if __name__ == "__main__":
    plot()
