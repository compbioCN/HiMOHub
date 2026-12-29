from draw_ibd import *


def s9():
    p = Page("S9", height=240)
    ax = add(
        p,
        (0, 0, 65, 55),
        "Donor shuffling",
        V,
        "null.tsv.gz",
        "For each IFN blood and ileum combination, donors were shuffled 5,000 times within project pair and inflammatory status. Dots indicate observed correlations in 84 paired donors. The 12 tests including Epi29 were corrected jointly. M, T and E denote myeloid cells, T cells and epithelium. Blood is given first.",
        (13, 9, 3, 12),
    )
    z = pd.read_csv(old / "derived/null.tsv.gz", sep="\t").query('panel=="IFN"')
    w = get("pair_test").query('panel=="IFN"').set_index(["blood", "ileum"])
    for j, (a, b) in enumerate(w.index):
        h = z[(z.blood == a) & (z.ileum == b)]
        vv = ax.violinplot(
            h.shuffled, positions=[j], orientation="horizontal", widths=0.78, showextrema=False
        )
        for u in vv["bodies"]:
            u.set_facecolor(BLUE)
            u.set_alpha(0.57)
            u.set_linewidth(0)
        ax.scatter(w.loc[(a, b), "observed"], j, c=RED, s=13, zorder=3)
    pin(ax, [a[0] + " to " + b[0] for a, b in w.index])
    ax.set(xlabel="IFN rank correlation", xlim=(-0.5, 0.68))
    ax = add(
        p,
        (65, 0, 58, 55),
        "Ileal IFN contrast",
        V,
        "verse_gap",
        "Difference between blood correlations with ileal myeloid and ileal epithelial IFN scores. All 84 qualifying donors and the 61 with both sites in one accession were analyzed separately. Intervals are 95% percentiles of 5,000 paired donor bootstraps.",
        (16, 9, 3, 12),
    )
    d = rd("verse_gap")
    for i, a in enumerate(["MonoMac", "T"]):
        for j, b in enumerate(["All", "Matched project"]):
            u = d[(d.blood == a) & (d.subset == b)].iloc[0]
            interval(ax, i + (j - 0.5) * 0.4, u[["diff", "lo", "hi"]], [TEAL, PURPLE][j])
    pin(ax, ["Myeloid", "T cells"])
    ax.set(xlim=(0, 1.05), ylim=(1.5, -1.1), xlabel="Δρ (myeloid − epi.)")
    ax.set_xticks([0, 0.3, 0.6, 0.9])
    key(ax, ["84 pairs", "61 pairs"], [TEAL, PURPLE], n=2, loc="upper center")
    ax = add(
        p,
        (123, 0, 60, 55),
        "Epithelial Epi29",
        V,
        "adjust",
        "Inflamed minus uninflamed group differences in the ileal epithelial score relative to blood. Raw estimates compare medians. Models adjust for accession pair and additionally for cell and count depth. Intervals use 3,000 donor bootstraps.",
        (17, 9, 4, 12),
    )
    g = get("adjust")
    vzero(ax)
    for i, a in enumerate(["raw_median", "source", "source_and_depth"]):
        for j, b in enumerate(["all", "same_accession"]):
            u = g[(g.adjustment == a) & (g.cohort == b)].iloc[0]
            interval(
                ax,
                i + (j - 0.5) * 0.27,
                u[["adjusted_mean_difference", "lower95", "upper95"]],
                [TEAL, PURPLE][j],
            )
    pin(ax, ["Raw", "Project", "+ Depth"])
    ax.set(xlabel="Ileum − blood gap", xlim=(-0.2, 0.76))
    ax.set_xticks([0, 0.3, 0.6])
    ax = add(
        p,
        (0, 55, 58, 55),
        "Serum coverage",
        O,
        "serum",
        "Coverage of 92 Olink assays in 118 CD and 68 UC participants. Nonmissing measurements were required for at least 60% of each group, plus five distinct values. Seventy-seven assays were eligible in both diseases.",
        (13, 9, 4, 12),
    )
    a = get("serum").query("endpoint=='pathology'")
    for d, n, c in zip(dxs, [118, 68], dxcols):
        ax.plot(range(1, 93), 100 * np.sort(a["n_" + d])[::-1] / n, c=c, lw=1.7)
    ax.axhline(60, c="black", ls="--", lw=0.68)
    ax.set(xlabel="Assay rank", ylabel="Coverage (%)", ylim=(-3, 110))
    key(ax, dxs, dxcols, loc="lower left")
    for j, k in enumerate(["tissue_29", "pathology"]):
        ax = add(
            p,
            (58 + 62 * j, 55, 62 + j, 55),
            ["Epi29", "Histology"][j] + " and serum",
            O,
            "serum",
            "Each point represents an Olink protein, comparing adjusted rank correlations across diagnoses. CXCL9 is highlighted as a common comparator. None passed joint FDR control over the 184 assay and outcome combinations. Tissue and histology use the same participant set.",
            (14, 9, 4, 12),
        )
        d = get("serum").query("endpoint==@k").dropna(subset=["rho_CD", "rho_UC"])
        hzero(ax)
        vzero(ax)
        ax.scatter(
            d.rho_CD,
            d.rho_UC,
            c=np.where(d.assay == "CXCL9", RED, BLUE),
            s=np.where(d.assay == "CXCL9", 24, 10),
            ec="white",
            lw=0.2,
        )
        u = d[d.assay == "CXCL9"].iloc[0]
        ax.annotate(
            "CXCL9",
            (u.rho_CD, u.rho_UC),
            xytext=(0.42, 0.54),
            ha="right",
            arrowprops=dict(arrowstyle="-", color="black", lw=0.7),
        )
        ax.set(xlim=(-0.41, 0.5), ylim=(-0.45, 0.66), xlabel="CD partial ρ", ylabel="UC partial ρ")
    z = rd("ipss_assoc").query("scope=='Endoscopy'")
    for j, dx in enumerate(dxs):
        ax = add(
            p,
            (60 * j, 110, 60, 58),
            dx + " endpoints",
            Q + " and Supplementary Table 9",
            "ipss_assoc",
            "Same-day endoscopy and tissue histology in the first visit with both end points per person. CD uses SES-CD (36) and UC uses UCEIS (33). One additional CD visit with incompatible SES-CD values was excluded. Disease-specific published IPSS and bMIS are shown alongside tissue and serum features. Entries are unadjusted Spearman correlations.",
            (19, 8, 2, 7),
        )
        u = z[z.dx == dx].pivot(index="feature", columns="endpoint", values="rho")
        f = ["CXCL9", "serum_score", "IPSS", "matched_RNA", "bMIS", "E_DUOX", "tissue_score"]
        matrix(
            ax,
            u.loc[f, ["endoscopy", "pathology"]],
            ["Endo.", "Hist."],
            ["CXCL9", "Trio", "IPSS", "CXCL", "bMIS", "DUOX2", "Epi29"],
        )
    ax = add(
        p,
        (120, 110, 63, 58),
        "16S profiles",
        O,
        "index_site",
        "Same-day 16S and tissue RNA data were available with histology and serum for 18 CD participants. Shannon diversity uses observed ASV proportions. Colors separate biopsy and resection specimens. This comparison is descriptive.",
        (14, 9, 4, 12),
    )
    a = rd("index_site").dropna(subset=["shannon"])
    assert len(a) == 18
    ax.scatter(
        a.shannon, a.tissue_score, c=np.where(a.resected == 1, RED, BLUE), s=17, ec="white", lw=0.3
    )
    ax.set(
        xlabel="Shannon index",
        ylabel="Epi29",
        ylim=(a.tissue_score.min() - 0.3, a.tissue_score.max() + 1.3),
    )
    key(ax, ["Biopsy", "Resection"], [BLUE, RED], loc="upper left")
    for j, dx in enumerate(dxs):
        ax = add(
            p,
            (59 * j, 168, 59, 70),
            dx + " paired sites",
            Q,
            "pairs",
            "Within-person colorectal minus ileal differences in tissue score and histology on the same date. One serum observation corresponds to both sites. There were 28 CD and 21 UC participants. No gene-set contrast passed joint BH correction across 18 tests. Local associations remain exploratory.",
            (13, 9, 4, 13),
        )
        a = rd("pairs").query("dx==@dx")
        hzero(ax)
        vzero(ax)
        scatter(ax, a.tissue_score, a.pathology, dxcols[j], "Δ Epi29", "Δ histology")
        mark(
            ax,
            "ρ = " + f2(a.tissue_score.corr(a.pathology, method="spearman")),
            bbox=dict(fc="white", lw=0, pad=0.3),
        )
    ax = add(
        p,
        (118, 168, 65, 70),
        "Center and person splits",
        Q + " and Supplementary Table 9",
        "comparison",
        "Held-out R² for histology. C and P denote center holdout and repeated fivefold person splits. Each model includes the same clinical and sampling covariates. The final two models combine bMIS or IPSS with Epi29. IPSS and bMIS were derived from IBDome.",
        (20, 9, 3, 13),
    )
    w = (
        rd("comparison")
        .query("subset=='All'")
        .pivot(index="features", columns=["cohort", "split"], values="R2")
    )
    feats = [
        "Covariates",
        "CXCL9",
        "OSM",
        "Serum trio",
        "Serum panel",
        "IPSS",
        "bMIS",
        "DUOX",
        "Epi29",
        "bMIS + Epi29",
        "IPSS + Epi29",
    ]
    matrix(
        ax,
        w.loc[feats],
        ["C", "P", "C", "P"],
        [
            "Clinical",
            "CXCL9",
            "OSM",
            "Trio",
            "Panel",
            "IPSS",
            "bMIS",
            "DUOX2",
            "Epi29",
            "bMIS +",
            "IPSS +",
        ],
        0.60,
    )
    ax.set_xlabel("CD            UC")
    p.save()
    write()


if __name__ == "__main__":
    s9()
