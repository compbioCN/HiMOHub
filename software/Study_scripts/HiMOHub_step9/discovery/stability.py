from programs import *


def s3():
    p = Page("S3", 190)
    t = df("grid.tsv")
    for j, (metric, title, lab) in enumerate(
        [
            ("loss", "Donor holdout", "Residual energy"),
            ("stability", "Random starts", "Mean cosine"),
        ]
    ):
        a = p.panel("AB"[j], (61 * j, 0, 61, 61), title, (14, 11, 4, 12))
        for (pr, c, _, _), co in zip(focus, cols):
            b = t[(t.p == pr) & (t.cluster == c)]
            a.plot(b["rank"], b[metric], color=co, lw=1.35)
            s = b[b["rank"] == b.K]
            a.scatter(s.K, s[metric], s=17, c=co, zorder=4, edgecolor="white", lw=0.45)
        a.set_xticks([3, 6, 9, 12])
        a.set_xlabel("Factor rank")
        a.set_ylabel(lab)
        a.yaxis.set_major_locator(MaxNLocator(4))
    a = p.panel("C", (122, 0, 61, 61), "Resampled donors", (14, 11, 4, 12))
    u = df("bootstrap.tsv")
    box(
        a,
        [u[u.signature == k].overlap for _, _, _, k in focus],
        list("TMEGA"),
        cols,
        "Genes retained",
    )
    for j, (metric, title, lab) in enumerate(
        [
            ("median", "Cell sampling", "Rank correlation"),
            ("bias", "Depth bias", "Score difference"),
        ]
    ):
        a = p.panel("DE"[j], (61 * j, 61, 61, 63), title, (15, 10, 4, 13))
        v = df("../evaluation/downsample/summary.tsv")
        for i, (pr, c, _, k) in enumerate(focus[:3]):
            b = v[v.signature == k].sort_values("depth")
            a.plot(b.depth, b[metric], "-o", color=cols[i], ms=4)
            if j == 0:
                a.fill_between(b.depth, b.lo, b.hi, color=cols[i], alpha=0.12)
        a.set_xticks([20, 50, 100])
        a.set_xlabel("Cells per donor")
        a.set_ylabel(lab)
        a.yaxis.set_major_locator(MaxNLocator(4))
        if j == 1:
            line(a)
            legend(a, ["T", "M", "E"], cols[:3], "lower right", 3)
    a = p.panel("F", (122, 61, 61, 63), "Remove top genes", (15, 10, 5, 13))
    for i, (pr, c, _, k) in enumerate(focus):
        b = E[E.cluster == c].pivot(index=["p", "dx"], columns="signature", values="beta")
        a.scatter(b[k], b[k + "_trim"], s=16, c=cols[i], edgecolor="white", lw=0.4)
    a.plot([-1, 1.8], [-1, 1.8], lw=0.7, color="black", ls="--", zorder=-2)
    a.set(xticks=[-1, 0, 1], yticks=[-1, 0, 1], xlabel="Full effect (SD)", ylabel="Trimmed (SD)")
    a = p.panel("G", (0, 124, 61, 66), "Single gene vs set", (15, 10, 4, 13))
    for i, (pr, c, _, k) in enumerate(focus):
        b = E[E.cluster == c].pivot(index=["p", "dx"], columns="signature", values="beta")
        a.scatter(b[k], b[k + "_top"], s=17, c=cols[i], edgecolor="white", lw=0.4)
    a.plot([-1, 1.8], [-1, 1.8], lw=0.7, color="black", ls="--", zorder=-2)
    a.set(xticks=[-1, 0, 1], yticks=[-1, 0, 1], xlabel="Full effect (SD)", ylabel="Top gene (SD)")
    a = p.panel("H", (61, 124, 61, 66), "Earlier IFN scores", (16, 10, 4, 13))
    for i, (pr, c, _, k) in enumerate(focus[:2]):
        b = E[E.cluster == c].pivot(index=["p", "dx"], columns="signature", values="beta")
        a.scatter(b[k], b["MP_" + c + "_01"], s=18, c=cols[i], lw=0.25, edgecolor="white")
    a.plot([-1, 1.8], [-1, 1.8], lw=0.7, color="black", ls="--", zorder=-2)
    a.set(xticks=[-1, 0, 1], yticks=[-1, 0, 1], xlabel="New effect (SD)", ylabel="Prior genes (SD)")
    a = p.panel("I", (122, 124, 61, 66), "Other blood sources", (15, 10, 5, 15))
    b = df("transfers.tsv")
    for i, (pr, c, _, k) in enumerate(focus[:2]):
        h = b[
            (b.p == pr)
            & b.signature.str.contains("_blood__")
            & ~b.signature.str.startswith(pr)
            & (b.cluster == c)
        ]
        q = h.assign(origin=h.signature.str.split("__").str[0])
        for j, key in enumerate(blood[1:]):
            y = q[q.origin == key].beta
            if len(y):
                a.scatter(
                    j + (0.13 if i else -0.13) + np.linspace(-0.045, 0.045, len(y)),
                    y,
                    s=12,
                    lw=0,
                    c=cols[i],
                )
    a.set_xticks(
        range(5),
        ["RA 1", "RA 2", "JDM", "Sepsis", "Liver"],
        rotation=47,
        ha="right",
        rotation_mode="anchor",
    )
    a.set_ylabel("SLE effect (SD)")
    line(a)
    a.set_xlim(-0.48, 4.52)
    legend(a, ["T", "M"], cols[:2], "upper right", 2, bbox_to_anchor=(1, 1.16))
    details(
        p,
        [
            (
                "Consensus NMF",
                "grid.tsv",
                "Reconstruction loss as a fraction of squared signal in a 20% donor holdout. Lines and colors follow the five programs in C, with dots at the selected rank. Selection uses these donors, so the errors describe tuning.",
            ),
            (
                "Consensus NMF",
                "grid.tsv",
                "Mean cosine to a matched consensus over 30 random starts at each rank, with the same split as A.",
            ),
            (
                "Consensus NMF",
                "bootstrap.tsv",
                "Best overlap among 30 leading genes after repeating feature selection and fitting four starts at the fixed rank in each of 30 donor bootstraps. T and M indicate IFN programs, E ileal DUOX, G microglial CCL3, A astrocyte SOCS3. These colors also apply to A, B, F and G.",
            ),
            (
                "Count matrices",
                "../evaluation/downsample/summary.tsv",
                "Median Spearman correlation with the full donor score over ten draws. Shading spans the observed range. Each draw used nested samples of 20, 50 or 100 cells per donor in T cells (261 donors), monocytes and macrophages (259), and epithelium (248).",
            ),
            (
                "Count matrices",
                "../evaluation/downsample/summary.tsv",
                "Mean resampled minus full score. The rank correlation in D does not imply absolute agreement.",
            ),
            (
                "Effects",
                "effects.tsv",
                "Standardized case differences with all 30 genes and after removing the five highest weights from each program. Each point represents a lineage and study comparison.",
            ),
            (
                "Effects",
                "effects.tsv",
                "The same contrast estimated with the full score or the leading single gene. Dashed lines in F–H mark equality.",
            ),
            (
                "Prior signatures",
                "effects.tsv",
                "Previous MP_T_01 and MP_MonoMac_01 lists rescored on the frozen donor aggregates. Points use the same studies and models as the newly learned IFN factors.",
            ),
            (
                "Transfers",
                "transfers.tsv",
                "Each dot is a factor trained in another blood source and scored in SLE blood in the same lineage. This includes all measurable factors, including weak ones. Liver refers to the blood dataset for metabolic liver disease.",
            ),
        ],
    )


if __name__ == "__main__":
    s3()
