from figures import *
import drawlib


def orig(p):
    return drawlib.df(prev / p)


def orig_read(p):
    return drawlib.read(prev / p)


def finish(p, items):
    items = [
        (
            s,
            go + f,
            n.replace("of Fig. 2B", "of Supplementary Fig. 3C").replace(
                "in Fig. 2B", "in Supplementary Fig. 3C"
            ),
        )
        for s, f, n in items
    ]
    if p.name == "S1":
        a = p.panel("I", (0, 206, 91, 41), "Source coverage by subtype", (16, 8, 4, 12))
        e = df("eligibility.tsv")
        v = e[e.level == "subtype"].copy()
        v["lin"] = v.cluster.str.split(".").str[0]
        for lin, t in v.groupby("lin"):
            a.scatter(
                np.maximum(t.max_n, 0.75),
                t.sources,
                s=12,
                alpha=0.7,
                c=LINE.get(lin, BLUE),
                ec="white",
                lw=0.25,
            )
        a.set(xscale="log", xlabel="Largest donor group", ylabel="Sources", xticks=[1, 10, 100])
        a.set_xticklabels([1, 10, 100])
        a.axvline(15, color="black", lw=0.6, ls="--")
        a = p.panel("J", (91, 206, 92, 41), "Subtype coverage", (22, 8, 4, 11))
        x = (
            v.groupby("lin")
            .agg(y=("cluster", "size"), z=("fits", lambda t: (t > 0).sum()))
            .nlargest(5, "y")
        )
        a.barh(range(5), x.y, color=PAL[1])
        a.barh(range(5), x.z, color=TEAL)
        a.set_yticks(range(5), x.index)
        a.invert_yaxis()
        a.set_xlabel("Number of subtypes")
        legend(a, ["Fitted", "Below cutoff"], [TEAL, PAL[1]], "lower right", 1)
        items.extend(
            [
                (
                    "Model eligibility",
                    "eligibility.tsv",
                    "Each point is a numbered subtype. The horizontal axis gives the largest within-stratum donor count after cell and depth filters. Zeros plot at 0.75. The dashed line marks the 15-donor NMF threshold. Color identifies lineage.",
                ),
                (
                    "Model eligibility",
                    "eligibility.tsv",
                    "Number of subtypes meeting the local modeling criteria in at least one source, among the five classes with the most named clusters.",
                ),
            ]
        )
    if p.name == "S2":
        for j, (title, yvar, yl) in enumerate(
            [
                ("Scrublet", "flagged", "Flagged (%)"),
                ("Dual markers", "mixed", "Mixed (%)"),
                ("Erythroid", "ery", "Signal (%)"),
            ]
        ):
            a = p.panel("JKL"[j], (45.75 * j, 180, 45.75, 66), title, (12, 9, 2, 14))
            if j == 0:
                v = df("scrublet.tsv")
                v["pc"] = 100 * v.flagged / v.n
                box(
                    a,
                    [v.pc[v.modality == k] for k in ["cell", "nucleus"]],
                    ["Cells", "Nuclei"],
                    [BLUE, PURPLE],
                    yl,
                )
                items.append(
                    (
                        "Subset QC",
                        "scrublet.tsv",
                        "One point per screened donor stratum, up to 4,000 profiles. Scrublet uses expected rate 0.06, 18 principal components and locally determined thresholds. This screen is indicative and cannot estimate source-wide doublet rates.",
                    )
                )
            else:
                v = df("qc_all.tsv")
                v["pc"] = 100 * v[yvar] / v.n
                labs = ["T", "B", "MonoMac", "Epithelial", "Fibroblast", "Microglia"]
                for i, (k, col) in enumerate(zip(["cell", "nucleus"], [BLUE, PURPLE])):
                    z = v[v.modality == k].set_index("type").reindex(labs)
                    a.bar(np.arange(6) + 0.36 * i - 0.18, z.pc, 0.36, color=col)
                a.set_xticks(range(6), ["T", "B", "M", "E", "F", "G"])
                a.set_ylabel(yl)
                a.set_xlabel("Class")
                a.set_ylim(0, v[v.type.isin(labs)].pc.max() * 1.36)
                legend(a, ["Cells", "Nuclei"], [BLUE, PURPLE], "upper center", 1)
                items.append(
                    (
                        "Selected atlas",
                        "qc_all.tsv",
                        (
                            "Two or more of twelve marker signatures with mean normalized expression at least 0.5. "
                            if j == 1
                            else "HBA1, HBA2, HBB and AHSP mean score of at least 0.5 outside erythroid cells. "
                        )
                        + "T cells, B cells, monocytes/macrophages, epithelium, fibroblasts and microglia. These are review flags. Overlap, incomplete marker coverage and ambient RNA can all affect rates. No profiles were removed.",
                    )
                )
        a = p.panel("M", (137.25, 180, 45.75, 66), "Integration", (13, 9, 3, 14))
        m = orig("../clinical/derived/mixing.tsv")
        for j, (cat0, col) in enumerate(zip(["source", "lineage"], [BLUE, TEAL])):
            delta = 100 * (m[cat0 + "_after"] - m[cat0 + "_before"])
            a.scatter(
                j + np.random.default_rng(71).uniform(-0.22, 0.22, len(delta)),
                delta,
                c=col,
                s=7,
                lw=0,
                alpha=0.65,
            )
            a.hlines(delta.median(), j - 0.26, j + 0.26, color="black")
        a.set(
            xticks=[0, 1],
            xticklabels=["Study", "Class"],
            xlim=(-0.47, 1.47),
            ylabel="Neighbor shift (pp)",
        )
        line(a)
        items.append(
            (
                "Atlas reference",
                go + "../clinical/derived/mixing.tsv",
                "Shift in the fraction of 15 nearest cosine neighbors sharing a study or lineage after integration. Each dot represents one tissue and technology stratum. The 35,878 reference profiles were balanced across source groups within strata. Lineage informed integration. Black bars are medians.",
            )
        )
    if p.name == "S3":
        for j, k in enumerate(["T", "MonoMac"]):
            a = p.panel(
                "JK"[j],
                (61 * j, 190, 61, 56),
                ("T cell" if j == 0 else "Myeloid") + " IFN in SLE",
                (14, 9, 4, 12),
            )
            e = df("spectra_scores.tsv")
            v = e[(e.p == "218acb_blood") & (e.lineage == k) & (e.label == ["T_IFN", "M_IFN"][j])]
            a.scatter(v.score, zscore(v.spectra), s=8, color=LINE[k], alpha=0.68, lw=0)
            a.set(xlabel="NMF gene score", ylabel="Spectra (SD)")
            a.text(
                0.04,
                0.88,
                "ρ = %.2f" % stats.spearmanr(v.score, v.spectra).statistic,
                transform=a.transAxes,
            )
            items.append(
                (
                    "Spectra",
                    "spectra_scores.tsv",
                    "Mean donor activity of the Spectra factor with the most IFN genes among its top 30 markers, standardized within SLE blood, plotted against the donor pseudobulk score. Up to 40 profiles per donor enter the single-cell fit.",
                )
            )
        a = p.panel("L", (122, 190, 61, 56), "Method agreement", (13, 10, 3, 13))
        v = df("spectra.tsv")
        for j, (k, l) in enumerate([("T", "T_IFN"), ("MonoMac", "M_IFN")]):
            z = (
                v[(v.lineage == k) & (v.label == l)]
                .set_index("p")
                .loc[[blood[x] for x in [0, 3, 4]]]
            )
            a.bar(np.arange(3) + 0.34 * j - 0.17, z.rho, width=0.34, color=LINE[k])
        a.set(
            xticks=range(3),
            xticklabels=["SLE", "JDM", "Sepsis"],
            ylabel="Spearman ρ",
            ylim=(0, 1.28),
            yticks=[0, 0.5, 1],
        )
        legend(a, ["T", "Myeloid"], [LINE["T"], LINE["MonoMac"]], "upper center", 2)
        items.append(
            (
                "Spectra",
                "spectra.tsv",
                "Donor rank concordance after fitting each cohort and lineage separately. Marker overlap determined the choice of Spectra factor. These models used pathway priors and measure agreement within a cohort.",
            )
        )
    if p.name == "S4":
        a = p.panel("J", (0, 202, 61, 45), "Gene deletion", (14, 9, 4, 12))
        v = df("lipid.tsv")
        v = v[(v.lineage == "Microglia") & (v["class"] == "deletion")]
        box(
            a, [v.beta[v.age == s] for s in [0, 80]], ["All", "≥80 yr"], [TEAL, BLUE], "Effect (SD)"
        )
        items.append(
            (
                "Cortical nuclei",
                "lipid.tsv",
                "Each point represents a different single-gene deletion from the 14-gene microglial lipid program in the depth-adjusted AD comparison. The age restrictions overlap.",
            )
        )
        a = p.panel("K", (61, 202, 61, 45), "Donor influence", (14, 9, 4, 12))
        c = df("coupled.tsv")
        for h, col in [(True, RED), (False, BLUE)]:
            w = c[(c.pair == 0) == h]
            a.scatter(
                w.n, np.maximum(w.r - w.leave_min, w.leave_max - w.r), s=10, c=col, alpha=0.73, lw=0
            )
        a.set(xscale="log", xlabel="Donors", ylabel="Max. shift in r", xticks=[20, 100, 500])
        a.minorticks_off()
        a.set_xticklabels([20, 100, 500])
        legend(a, ["IFN", "Other"], [RED, BLUE], "upper right")
        items.append(
            (
                "Influence",
                "coupled.tsv",
                "Largest absolute shift in partial correlation after dropping one donor from the fitted residuals. Red indicates T and myeloid IFN comparisons. Covariate fits are held fixed.",
            )
        )
        a = p.panel("L", (122, 202, 61, 45), "Source exclusion", (14, 9, 4, 12))
        v = df("family_effects.tsv.gz")
        v = (
            v[(v.program == "PF004") & (v.split != "fixed")]
            .pivot(index=["p", "dx", "cluster"], columns="split", values="beta")
            .dropna()
        )
        a.scatter(v.source, v.disease, s=8, c=TEAL, lw=0, alpha=0.73)
        a.plot([-2.3, 2.3], [-2.3, 2.3], ls="--", lw=0.75, c="black")
        a.set(xlabel="Source fold (SD)", ylabel="Disease fold (SD)")
        items.append(
            (
                "PF004",
                "family_effects.tsv.gz",
                "Case effects when the test source group or all sources linked to the disease are excluded from gene voting. Each point represents one model. The original graph defines family membership.",
            )
        )
    details(p, items)
