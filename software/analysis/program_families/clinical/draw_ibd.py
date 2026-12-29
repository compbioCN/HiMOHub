from render import *

V = "IBDverse"
O = "IBDome v1.0.1"
Q = O + " and IBDome Supplementary Table 8"
cd, uc = PURPLE, TEAL
dxs = ["CD", "UC"]
dxcols = [cd, uc]
features = ["IPSS", "E_DUOX", "tissue_score", "CXCL9", "matched_RNA", "serum_score"]


def main():
    p = Page("F6", height=241)
    v = get("verse")
    ax = add(
        p,
        (0, 0, 183, 25),
        "",
        V + " and " + O,
        "index_site",
        "Two separate studies of paired intestinal and blood specimens. IBDverse contributes 84 Crohn’s disease (CD) donors. In IBDome 118 CD and 68 ulcerative colitis (UC) participants have matched serum proteomics, tissue RNA and histology. The studies do not share a subject identifier.",
        (6, 1, 1, 1),
    )
    bare(ax, 176, 23)
    for j, t in enumerate(["IBDverse", "IBDome"]):
        x = 86 * j
        ax.text(x + 1, 18, t, weight="bold", size=10)
        ax.text(x + 1, 12, "84 CD" if not j else "118 CD, 68 UC")
        ax.text(x + 1, 6, "Single cells" if not j else "Bulk profiles")
        icon(ax, "blood", x + 33, 14, 5)
        icon(ax, "bowel" if not j else "slide", x + 52, 14, 5.4)
        ax.plot([x + 37, x + 44], [14, 14], c="black", lw=0.9)
        ax.text(x + 33, 2, "Blood" if not j else "Serum", ha="center")
        ax.text(x + 52, 2, "Ileum" if not j else "Tissue", ha="center")
        arr(ax, x + 60, 14, x + 65, 14)
        ax.text(x + 67, 14, "Cell\nscores" if not j else "Site\nscores", va="center")
    ax.axvline(83, lw=0.65, c=PAL[15])
    for j, (title, k) in enumerate(
        [("Ileal myeloid cells", "MonoMac"), ("Ileal epithelium", "Epithelial")]
    ):
        ax = add(
            p,
            (58 * j, 25, 58, 54),
            title,
            V,
            "verse",
            "Each point is one donor with blood and ileal measurements. Blue denotes uninflamed ileum (41), red inflamed ileum (43). IFN is a ten-gene interferon score based on donor pseudobulks in each lineage. Myeloid refers to monocytes and macrophages. Lines indicate ordinary least squares fits with pointwise 95% confidence bands. The inset reports Spearman correlation.",
            (12, 8, 4, 11),
        )
        x = v.IFN_MonoMac_blood
        y = v["IFN_" + k + "_ileum"]
        scatter(
            ax, x, y, np.where(v.status.eq("inflamed"), RED, BLUE), "Blood myeloid IFN", "Ileal IFN"
        )
        if j == 0:
            ax.set_ylim(top=10.52)
            key(ax, ["Inflamed", "Uninflamed"], [RED, BLUE], loc="upper center", n=2)
        mark(
            ax,
            "ρ = " + f2(ss.spearmanr(x, y).statistic).replace("−0.00", "0.00"),
            (0.03, 0.81 if not j else 0.97),
            bbox=dict(fc="white", lw=0, pad=0.3),
        )
    ax = add(
        p,
        (116, 25, 67, 54),
        "Blood to ileum",
        V,
        "pair_test",
        "Rank correlations of scores from T cells (T) or myeloid cells (M) in blood with ileal populations. Each row uses the same program in both compartments. Epi29 is an epithelial expression signature. The same participant contributed both samples.",
        (17, 9, 3, 14),
    )
    w = get("pair_test")
    a = w.pivot(index=["panel", "blood"], columns="ileum", values="observed").loc[
        [(i, j) for i in ["IFN", "Epi29"] for j in ["MonoMac", "T"]], ["MonoMac", "T", "Epithelial"]
    ]
    matrix(
        ax,
        a,
        ["Myel.", "T", "Epi."],
        ["M IFN", "T IFN", "M Epi29", "T Epi29"],
        0.6,
        lambda u: "0.00" if abs(u) < 0.005 else f"{u:.2f}",
    )
    ax.set_xlabel("Ileal lineage")
    ax = add(
        p,
        (0, 79, 70, 54),
        "Ileal scores from blood",
        V,
        "performance",
        "Out-of-fold R² with 10 repeats of fivefold donor splits. Models use blood depth and add lineage fractions, a pooled score or separate cell type scores. M, T and E denote ileal myeloid cells, T cells and epithelium. E29 is epithelial Epi29. Tuning was nested within each training fold.",
        (20, 9, 2, 12),
    )
    zz = (
        get("performance")
        .query('cohort=="IBDverse" and subset=="All"')
        .pivot(index="features", columns="endpoint", values="R2")
    )
    matrix(
        ax,
        zz.loc[
            ["Blood depth", "Fractions", "Pooled", "Cell scores", "Joint"],
            ["IFN_MonoMac_ileum", "IFN_T_ileum", "IFN_Epithelial_ileum", "Epi29_Epithelial_ileum"],
        ],
        ["M", "T", "E", "E29"],
        ["Depth", "Fractions", "Pooled", "By cell", "Joint"],
        0.46,
    )
    ax.set_xlabel("Held-out R²")
    ax = add(
        p,
        (70, 79, 65, 54),
        "Histology",
        Q,
        "ipss_assoc",
        "Spearman correlations with histology using the first eligible visit per participant. CD and UC use modified Naini–Cortina and Riley scores respectively. IPSS is the original published disease-specific serum score. Tissue RNA signatures include the DUOX2 program and Epi29. Bars show 95% intervals across 4,000 participant bootstraps.",
        (17, 8, 3, 12),
    )
    z = rd("ipss_assoc").query('scope=="Index"')
    coef(
        ax,
        z,
        dxs,
        "dx",
        "rho",
        "lo",
        "hi",
        [("CXCL9", "CXCL9"), ("IPSS", "IPSS"), ("DUOX2", "E_DUOX"), ("Epi29", "tissue_score")],
        dxcols,
    )
    ax.set(xlim=(-0.06, 1.04), ylim=(3.5, -1.2), xlabel="Spearman ρ")
    key(ax, dxs, dxcols, n=2, loc="upper left")
    ax = add(
        p,
        (135, 79, 48, 54),
        "UC endpoints",
        Q,
        "ipss_endpoint",
        "In the 33 UC participants with same-day endoscopy, the difference in correlations is calculated as endoscopy minus histology. The two end points were resampled jointly. The original IPSS was derived in IBDome.",
        (16, 9, 3, 12),
    )
    z = rd("ipss_endpoint").query('dx=="UC"')
    vzero(ax)
    for i, k in enumerate(["CXCL9", "IPSS", "E_DUOX", "tissue_score"]):
        interval(ax, i, z[z.feature == k].iloc[0][["delta", "lo", "hi"]], uc)
    pin(ax, ["CXCL9", "IPSS", "DUOX2", "Epi29"])
    ax.set(xlim=(-0.52, 0.59), xlabel="Δρ")
    ax.set_xticks([-0.4, 0, 0.4])
    z = rd("ipss_resid").query('feature=="tissue_score"')
    for j, dx in enumerate(dxs):
        ax = add(
            p,
            (44 * j, 133, 44, 55),
            dx + " after IPSS",
            Q,
            "ipss_resid",
            "Tissue Epi29 and histology standardized within disease and residualized on published IPSS, age, sex, center, tissue region and procedure. Shown are partial Pearson correlations and ordinary least squares trends. HC3 intervals are in ipss_adjust.tsv.",
            (13, 8, 4, 12),
        )
        y = z[z.dx == dx]
        scatter(ax, y.rtissue, y.rpath, dxcols[j], "Residual Epi29", "Residual histology")
        mark(ax, "r = " + f2(y.rtissue.corr(y.rpath)), bbox=dict(fc="white", lw=0, pad=1.3))
    ax = add(
        p,
        (88, 133, 46, 55),
        "Tissue RNA",
        Q,
        "ipss_adjust",
        "Standardized coefficients for tissue RNA in separate histology models adjusted for serum IPSS, age, sex, site, procedure and center. CXCL denotes mean tissue RNA of CXCL9, CXCL10 and CXCL11. Intervals use HC3 errors and a t reference.",
        (14, 9, 3, 12),
    )
    coef(
        ax,
        rd("ipss_adjust"),
        dxs,
        "dx",
        "slope",
        "lo",
        "hi",
        [("CXCL", "matched_RNA"), ("DUOX2", "E_DUOX"), ("Epi29", "tissue_score")],
        dxcols,
    )
    ax.set(ylim=(2.5, -1.16), xlim=(-0.04, 0.89), xlabel="Effect (SD)", xticks=[0, 0.4, 0.8])
    key(ax, dxs, dxcols, loc="upper center", n=2)
    ax = add(
        p,
        (134, 133, 49, 55),
        "PF030 in tissue",
        Q,
        "pf030_models",
        "PF030 is the RFLNB family from Fig. 2G. The outcome is standardized histology. CD uses 94 ileal samples and UC uses 65 colorectal samples, one per participant. Rows include clinical variables alone, then IPSS and then Epi29 cumulatively. Error bars show HC3 95% intervals. The complete 19-gene score has no clear additional association in either group once Epi29 is included. Bulk tissue measurements cannot identify a specific cell of origin.",
        (14, 9, 3, 12),
    )
    e = rd("pf030_models")
    e = (
        e[
            ((e.dx == "CD") & (e.scope == "Index_ileum"))
            | ((e.dx == "UC") & (e.scope == "Index_colorectum"))
        ]
        .query("feature=='PF030'")
        .copy()
    )
    e["feature"] = e.scheme
    coef(
        ax,
        e,
        dxs,
        "dx",
        "beta",
        "lo",
        "hi",
        [("Base", "clinical"), ("+IPSS", "IPSS"), ("+Epi29", "IPSS+tissue_score")],
        dxcols,
    )
    ax.lines[0].set_ydata([0, 0.77])
    ax.set(ylim=(2.5, -1.16), xlim=(-0.86, 0.36), xlabel="Effect (SD)", xticks=[-0.8, -0.4, 0])
    key(ax, dxs, dxcols, loc="upper center", n=2)
    z = rd("comparison").query("subset=='All' and split=='center'")
    ax = add(
        p,
        (0, 188, 73, 53),
        "Center holdout",
        Q + " and Supplementary Table 9",
        "comparison",
        "Out-of-center histology R² in disease-specific ridge models fitted in one center and tested in the other, then pooled across the two held-out centers. All include age, sex, region and procedure. Panel denotes up to 92 serum assays. bMIS is the disease-specific published tissue score. The last model adds tissue Epi29 to IPSS. IPSS itself was previously developed in IBDome, so these are internal comparisons.",
        (27, 9, 3, 13),
    )
    y = z.pivot(index="features", columns="cohort", values="R2").loc[
        ["CXCL9", "Serum panel", "IPSS", "bMIS", "DUOX", "Epi29", "IPSS + Epi29"], dxs
    ]
    matrix(
        ax, y, dxs, ["CXCL9", "Serum panel", "IPSS", "bMIS", "DUOX2", "Epi29", "IPSS + Epi29"], 0.6
    )
    ax.set_xlabel("Histology R²")
    for j, dx in enumerate(dxs):
        ax = add(
            p,
            (73 + 55 * j, 188, 55, 53),
            dx + " error reduction",
            Q,
            "added",
            "Mean reduction in absolute histology error after adding tissue DUOX2 or Epi29 to IPSS. Center and person denote two-center holdout and repeated fivefold participant holdout. The 95% paired bootstrap intervals condition on the fitted predictions. Error units are specific to each disease.",
            (12, 10, 4, 9),
        )
        u = rd("added").query('dx==@dx and base=="IPSS"')
        hzero(ax)
        for t, k in enumerate(["center", "person"]):
            for i, h in enumerate(["IPSS + DUOX", "IPSS + Epi29"]):
                w = u[(u.scheme == k) & (u.full == h)].iloc[0]
                interval(
                    ax,
                    t + 0.21 * (i - 0.5),
                    w[["delta", "lo", "hi"]],
                    [GOLD, PURPLE][i],
                    False,
                    sz=5.2,
                )
        ax.set(
            xlim=(-0.55, 1.55),
            ylim=(-0.045, 0.66) if not j else (-0.1, 2.14),
            ylabel="MAE reduction",
        )
        ax.set_xticks([0, 1], ["Center", "Person"])
        key(ax, ["DUOX2", "Epi29"], [GOLD, PURPLE], n=2, loc="upper center")
    p.save()
    write()


if __name__ == "__main__":
    main()
