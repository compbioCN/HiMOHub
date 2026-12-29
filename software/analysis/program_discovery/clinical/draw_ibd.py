from art import *

V = "IBDverse"
I = "IBDome v1.0.1"
v = get("verse")
pc = get("performance")
ser = get("serum")
dc = [BLUE, RED]
ac = [TEAL, PURPLE]
labs = ["Uninflamed", "Inflamed"]
ds = ["CD", "UC"]


def f6():
    p = Page("F6", height=216)
    for i, (name, k, lims) in enumerate(
        [("Myeloid IFN response", "MonoMac", (2.9, 9.5)), ("T cell IFN response", "T", (2.9, 9.5))]
    ):
        ax = add(
            p,
            (i * 61, 0, 61, 54),
            name,
            V,
            "verse",
            "Interferon score in blood and ileum from 84 people with Crohn’s disease (CD). Each dot is one person. The "
            + ("monocyte/macrophage" if i == 0 else "T cell")
            + " score is the mean log2(1 + CPM) of ten genes after summing counts by person, cell type and site. Colors indicate ileal inflammation. Spearman correlation is shown.",
            (12, 9, 3, 12),
        )
        xx = "IFN_" + k + "_blood"
        yy = "IFN_" + k + "_ileum"
        for j, w in enumerate(labs):
            g = v[v.status == w.lower()]
            ax.scatter(g[xx], g[yy], s=12, c=dc[j], lw=0.3, ec="white")
        ax.set(xlim=lims, ylim=(2.9, 10.3), xlabel="Blood IFN score", ylabel="Ileal IFN score")
        ax.set_xticks([3, 5, 7, 9])
        ax.set_yticks([3, 5, 7, 9])
        mark(ax, "ρ = " + f2(ss.spearmanr(v[xx], v[yy]).statistic), (0.95, 0.05), "right", "bottom")
        key(ax, labs, dc, "upper left", n=2)
    ax = add(
        p,
        (122, 0, 61, 54),
        "Ileal epithelial cells",
        V,
        "verse",
        "Ileal epithelial Epi29 scores in the same CD participants. The 29 genes came from an earlier program that used this source. The contrast is descriptive. Boxes show interquartile ranges and medians. Whiskers extend to values within 1.5 interquartile ranges.",
        (12, 9, 4, 11),
    )
    for j, w in enumerate(labs):
        g = v[v.status == w.lower()]
        box(ax, g.Epi29_Epithelial_ileum, j, dc[j], wh=0.45, j=0.175, s=12)
    ax.set(ylabel="Epi29 score", xlim=(-0.56, 1.56), ylim=(2.6, 7.7))
    ax.set_xticks([0, 1], ["Uninflamed\n(n = 41)", "Inflamed\n(n = 43)"])
    ax = add(
        p,
        (0, 54, 91, 53),
        "Paired myeloid scores",
        V,
        "verse",
        "Epi29 in blood and ileal monocytes and macrophages. Lines connect measurements from the same person. Thick segments join group medians. The median within-person ileum minus blood contrast was 0.14 and 0.70 in the two groups.",
        (13, 9, 4, 8),
    )
    for j, w in enumerate(labs):
        g = v[v.status == w.lower()]
        x = [j * 1.38, j * 1.38 + 0.75]
        a = g[["Epi29_MonoMac_blood", "Epi29_MonoMac_ileum"]].values
        ax.plot(x, a.T, color=dc[j], alpha=0.34, lw=0.65)
        ax.scatter(np.repeat(x, len(g)), a.T.ravel(), color=dc[j], s=5, lw=0)
        ax.plot(x, np.median(a, axis=0), color="black", lw=1.5, marker="o", ms=4)
        ax.text(np.mean(x), 4.44, w, ha="center", va="center")
    ax.set_xticks([0, 0.75, 1.38, 2.13], ["Blood", "Ileum"] * 2)
    ax.set(ylim=(2.1, 4.62), xlim=(-0.27, 2.4), ylabel="Epi29 score")
    ax = add(
        p,
        (91, 54, 92, 53),
        "Ileal scores from blood",
        V,
        "performance",
        "Reduction in held-out mean absolute error (MAE) versus blood profile and UMI counts. Tested features were T and myeloid fractions, pooled blood scores, cell-specific scores and both fractions and cell scores. Endpoints are myeloid IFN and epithelial Epi29. Ten repeats of fivefold nested ridge regression. Conditional 95% intervals use 3,000 paired person resamples.",
        (28, 9, 4, 12),
    )
    e = pc.query("cohort=='IBDverse'").set_index(["features", "endpoint"])
    ax.axvline(0, ymax=0.82, ls=(0, (2.5, 3)), lw=0.72, c="black")
    for i, k in enumerate(["Fractions", "Pooled", "Cell scores", "Joint"]):
        for j, r in enumerate(["IFN_MonoMac_ileum", "Epi29_Epithelial_ileum"]):
            interval(
                ax, i + 0.35 * (j - 0.5), e.loc[(k, r), ["gain", "gain_low", "gain_high"]], ac[j]
            )
    pin(ax, ["Fractions", "Pooled", "Cell scores", "Both"])
    ax.set(ylim=(3.6, -1.34), xlim=(-0.04, 0.33), xlabel="MAE reduction")
    key(ax, ["Myeloid IFN", "Epithelial Epi29"], ac, loc="upper left", n=2)
    ax = add(
        p,
        (0, 107, 91, 54),
        "Histology and molecular scores",
        I,
        "partial",
        "Adjusted rank correlations with modified Naini–Cortina (118 CD) or modified Riley (68 ulcerative colitis, UC). Compare tissue Epi29, tissue CXCL9/10/11 RNA, the corresponding serum protein score and the paired difference in chemokine correlations. The bootstrap refits the age, sex, region, procedure, batch and center adjustment in 4,000 resamples.",
        (30, 9, 4, 12),
    )
    e = get("partial").query("selection=='one_per_person'").set_index(["metric", "dx"])
    ax.axvline(0, ymax=0.82, ls=(0, (2.5, 3)), lw=0.72, c="black")
    for i, r in enumerate(
        [
            "tissue_vs_pathology",
            "matched_RNA_vs_pathology",
            "serum_vs_pathology",
            "difference_matched_RNA_minus_serum_vs_pathology",
        ]
    ):
        for j, k in enumerate(ds):
            interval(
                ax, i + 0.35 * (j - 0.5), e.loc[(r, k), ["estimate", "lower95", "upper95"]], dc[j]
            )
    pin(ax, ["Tissue Epi29", "Tissue CXCL", "Serum CXCL", "CXCL contrast"])
    ax.set(ylim=(3.57, -1.27), xlim=(-0.12, 0.9), xlabel="Partial ρ or difference")
    key(ax, ["CD (118)", "UC (68)"], dc, loc="upper center", n=2)
    ax = add(
        p,
        (91, 107, 92, 54),
        "Serum protein associations",
        I,
        "serum",
        "Adjusted association of individual Olink assays with Epi29 or histology in each disease. Seventy-seven of 92 assays were testable for both. CXCL9 has the smallest joint P for Epi29. No association passed joint BH correction across 184 tests. The two disease analyses use separate participants.",
        (15, 9, 4, 12),
    )
    ax.axvline(0, ymax=0.83, ls=(0, (2.5, 3)), lw=0.72, c="black")
    hzero(ax)
    for j, r in enumerate(["tissue_29", "pathology"]):
        g = ser[ser.endpoint == r].dropna(subset=["p_both"])
        ax.scatter(g.rho_CD, g.rho_UC, c=[PURPLE, PAL[3]][j], s=13, lw=0.35, alpha=0.83, ec="white")
    ax.set(xlim=(-0.32, 0.55), ylim=(-0.28, 0.69), xlabel="CD, partial ρ", ylabel="UC, partial ρ")
    key(ax, ["Tissue Epi29", "Histology"], [PURPLE, PAL[3]], loc="upper left", n=2)
    spot = ser[(ser.assay == "CXCL9") & (ser.endpoint == "tissue_29")].iloc[0]
    ax.annotate(
        "CXCL9",
        xy=(spot.rho_CD, spot.rho_UC),
        xytext=(0.44, 0.535),
        ha="center",
        arrowprops={"arrowstyle": "-", "lw": 0.75, "shrinkB": 3},
    )
    for j, k in enumerate(ds):
        ax = add(
            p,
            (91 * j, 161, 91 + j, 55),
            k + " histology across centers",
            I,
            "performance",
            "Train in Berlin and test in Erlangen, then reverse the centers. The plotted reduction in MAE is relative to a model with age, sex, ileal site and resection indicator. All preprocessing and ridge tuning use training observations. Positive values indicate less error. Paired 95% bootstrap intervals condition on the held-out predictions. "
            + (
                "CD uses the modified Naini–Cortina score."
                if k == "CD"
                else "UC uses the modified Riley score."
            ),
            (28, 9, 4, 12),
        )
        t = pc.query(
            "cohort==@k and subset=='All' and split=='center' and endpoint=='pathology'"
        ).set_index("features")
        vzero(ax)
        for i, (r, c) in enumerate(
            zip(
                [
                    "CXCL9",
                    "Serum trio",
                    "Serum panel",
                    "Matched RNA",
                    "Tissue RNA",
                    "Serum + tissue",
                ],
                [TEAL, TEAL, TEAL, PURPLE, PURPLE, PAL[3]],
            )
        ):
            interval(ax, i, t.loc[r, ["gain", "gain_low", "gain_high"]], c, sz=4.0)
        pin(
            ax,
            ["CXCL9", "Serum trio", "Serum panel", "Tissue trio", "Tissue Epi29", "Panel + Epi29"],
        )
        ax.set(xlim=((-0.44, 0.78) if not j else (-0.56, 1.98)), xlabel="MAE reduction (points)")
    p.save()


def s9():
    p = Page("S9", height=209)
    ev = load(pilot / "IBDverse_pair_coverage.tsv")
    x = ev[ev.level.eq("any_lineage")].iloc[0]
    ns = pd.DataFrame(
        [
            ["Any pair", x.inflamed, x.uninflamed],
            ["Five groups", v.status.eq("inflamed").sum(), v.status.eq("uninflamed").sum()],
            [
                "One accession",
                (v.same & v.status.eq("inflamed")).sum(),
                (v.same & v.status.eq("uninflamed")).sum(),
            ],
        ],
        columns=["selection", "inflamed", "uninflamed"],
    )
    save(ns, "eligibility")
    ax = add(
        p,
        (0, 0, 90, 51),
        "Blood and ileum eligibility",
        V,
        "eligibility",
        "From 88 donors with both tissues, 84 had at least 20 named cells and 10,000 counts for each required population. These were blood and ileal T cells, blood and ileal monocytes/macrophages, and ileal epithelial cells. Sixty-one passed within a single accession.",
        (28, 9, 4, 12),
    )
    for i, k in ns.iterrows():
        ax.barh(i, k.uninflamed, color=BLUE, alpha=0.67, height=0.55)
        ax.barh(i, k.inflamed, left=k.uninflamed, color=RED, alpha=0.78, height=0.55)
        ax.text(k.uninflamed * 0.5, i, str(k.uninflamed), ha="center", va="center")
        ax.text(k.uninflamed + k.inflamed * 0.5, i, str(k.inflamed), ha="center", va="center")
    pin(ax, ns.selection)
    ax.set(xlim=(0, 95), ylim=(2.48, -1.14), xlabel="Participants")
    key(ax, labs, dc, loc="upper left", n=2, shape="s")
    ax = add(
        p,
        (90, 0, 93, 51),
        "Myeloid site differences",
        V,
        "adjust",
        "Within each person, subtract blood Epi29 from ileal Epi29. Compare inflamed and uninflamed groups by difference of medians and by adjusted mean differences. Models adjust for accession pair, then add log2 cells and log2 counts at both sites. Intervals use 3,000 person bootstraps.",
        (26, 9, 4, 12),
    )
    e = get("adjust").set_index(["adjustment", "cohort"])
    ax.axvline(0, ymax=0.8, ls=(0, (2.5, 3)), lw=0.72, c="black")
    for j, k in enumerate(["all", "same_accession"]):
        for i, r in enumerate(["raw_median", "source", "source_and_depth"]):
            interval(
                ax,
                i + (j - 0.5) * 0.39,
                e.loc[(r, k), ["adjusted_mean_difference", "lower95", "upper95"]],
                ac[j],
            )
    pin(ax, ["Medians", "Accession", "+ Depth"])
    ax.set(xlim=(-0.1, 0.73), ylim=(2.58, -1.17), xlabel="Inflamed − uninflamed")
    key(ax, ["All (84)", "Single accession (61)"], ac, loc="upper left", n=2)
    ax = add(
        p,
        (0, 51, 90, 52),
        "Within-group shuffling",
        V,
        "null.tsv.gz",
        "For each lineage and program, the distribution is based on 5,000 blood reassignments within the same inflammation and accession strata. Dots show the observed Spearman correlations. The full two-sided permutation tests and BH adjustment for 12 pairs are in pair_test.tsv.",
        (31, 9, 4, 12),
    )
    z = load(out / "null.tsv.gz")
    t = get("pair_test")
    for i, (s, k) in enumerate(
        [("IFN", "MonoMac"), ("IFN", "T"), ("Epi29", "MonoMac"), ("Epi29", "T")]
    ):
        u = z[(z.panel == s) & (z.ileum == k) & (z.blood == k)]
        y = t[(t.panel == s) & (t.ileum == k) & (t.blood == k)].observed.item()
        violin = ax.violinplot(
            u.shuffled, positions=[i], orientation="horizontal", showextrema=False, widths=0.8
        )
        violin["bodies"][0].set(facecolor=PAL[13], alpha=0.57)
        ax.plot(y, i, "o", color=RED, ms=5.5, mec="white", mew=0.5)
    pin(ax, ["Myeloid IFN", "T cell IFN", "Myeloid Epi29", "T cell Epi29"])
    ax.set(xlim=(-0.5, 0.65), ylim=(3.57, -1.28), xlabel="Blood–ileum ρ")
    key(ax, ["Shuffled", "Observed"], [PAL[13], RED], loc="upper center", n=2)
    ax = add(
        p,
        (90, 51, 93, 52),
        "Serum panel coverage",
        I,
        "serum",
        "Observed serum Olink measurements per assay among the 118 CD and 68 UC participants. The dotted line indicates 60% coverage. Assays also required five distinct values. Missing tests were included at P = 1 in the correction.",
        (14, 9, 4, 12),
    )
    s = ser[ser.endpoint == "pathology"]
    for dx, c, n in zip(ds, dc, [118, 68]):
        a = np.sort(s["n_" + dx].values) / n
        ax.plot(np.arange(1, len(a) + 1), a * 100, c=c, lw=1.45)
    ax.axhline(60, ls=(0, (3, 3)), color="black", lw=0.75)
    ax.set(xlim=(0, 94), ylim=(-3, 108), xlabel="Assay rank by coverage", ylabel="Coverage (%)")
    key(ax, ds, dc, loc="lower right", n=2)
    for j, dx in enumerate(ds):
        ax = add(
            p,
            (90 * j, 103, 90 + 3 * j, 53),
            dx + " sampling and endoscopy",
            I,
            "sensitivity",
            "Unadjusted Spearman correlations for histology, restricting to biopsy specimens or the main site ("
            + ("ileum" if not j else "colorectum")
            + "). The last row uses same-day endoscopy scores ("
            + ("SES-CD" if not j else "UCEIS")
            + ") from Berlin. Intervals use 3,000 person bootstraps. Numbers indicate participants.",
            (32, 9, 4, 12),
        )
        d = get("sensitivity").query("dx==@dx").set_index(["subset", "feat"])
        labels = []
        for i, (r, y) in enumerate(
            zip(
                ["all", "biopsy", "typical", "endoscopy"],
                ["All", "Biopsy", "Ileum" if not j else "Colorectum", "Endoscopy"],
            )
        ):
            for u, k in enumerate(["tissue_score", "serum_score"]):
                interval(ax, i + (u - 0.5) * 0.34, d.loc[(r, k), ["rho", "lo", "hi"]], ac[::-1][u])
            labels.append(y + " (" + str(int(d.loc[(r, k), "n"])) + ")")
        pin(ax, labels)
        ax.set(xlim=(-0.15, 0.98), ylim=(3.58, -1.35), xlabel="Spearman ρ")
        key(ax, ["Tissue Epi29", "Serum trio"], ac[::-1], loc="upper center", n=2)
    ax = add(
        p,
        (0, 156, 90, 53),
        "Center-specific errors",
        I,
        "performance",
        "Each row is an individual held-out center. Mean absolute error for disease-specific histology with serum-panel or tissue Epi29 features added to the clinical and sampling covariates. Bars show conditional 95% bootstrap intervals.",
        (33, 9, 4, 12),
    )
    t = pc.query("split=='center' and endpoint=='pathology'").set_index(
        ["cohort", "subset", "features"]
    )
    labels = []
    for i, (dx, center) in enumerate([(x, y) for x in ds for y in ["Berlin", "Erlangen"]]):
        labels.append(dx + " " + center)
        for j, k in enumerate(["Tissue RNA", "Serum panel"]):
            interval(
                ax,
                i + 0.34 * (j - 0.5),
                t.loc[(dx, center, k), ["mae", "mae_low", "mae_high"]],
                ac[::-1][j],
            )
    pin(ax, labels)
    ax.set(ylim=(3.57, -1.23), xlim=(0, 6.2), xlabel="MAE (points)")
    key(ax, ["Tissue", "Serum panel"], ac[::-1], loc="upper center", n=2)
    ax = add(
        p,
        (90, 156, 93, 53),
        "Same-day stool diversity",
        I,
        "ibdome",
        "Of 25 people with same-day RNA, serum protein and 16S data, 18 had CD, six were non-IBD and one lacked a diagnosis. The 18 CD participants had site-matched histology. Shannon entropy of observed ASV proportions is descriptive and depends on sequencing depth.",
        (14, 9, 4, 12),
    )
    d = get("ibdome").dropna(subset=["shannon"])
    assert len(d) == 18
    ax.scatter(d.shannon, d.pathology, s=17, color=BLUE, ec="white", lw=0.3)
    ax.set(
        xlim=(1.65, 4.3), ylim=(-0.7, 14), xlabel="Shannon diversity", ylabel="CD histology score"
    )
    mark(ax, "ρ = " + f2(ss.spearmanr(d.shannon, d.pathology).statistic))
    p.save()


if __name__ == "__main__":
    f6()
    s9()
    write()
