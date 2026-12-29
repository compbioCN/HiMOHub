from style import *
from gut import DX, DC, V, W, U, F, Z, S, col, COM, ips, adjust, scatterp


def S9():
    p = Page("S9", height=247)
    r = panelrow(0, 47, [46, 46, 44, 47])
    for j, name in enumerate(["MonoMac", "Epithelial"]):
        a = add(
            p,
            r[j],
            "Myeloid Epi29" if not j else "Epithelial Epi29",
            "verse",
            "Epi29 RNA score in ileal cells from the 84 blood and ileum donors in IBDverse. U indicates uninflamed and I inflamed ileum. Violin densities show the distribution with a median bar. Two-sided rank test with BH across ten tests spanning two eligibility rules.",
            (11, 8, 3, 8),
        )
        for m, v in enumerate(["uninflamed", "inflamed"]):
            violin(a, m, V.loc[V.status.eq(v), "Epi29_" + name + "_ileum"], [BLUE, RED][m])
        a.set_xticks([0, 1], ["U", "I"])
        a.set_ylabel("Ileal Epi29")
        a.set_ylim(top=a.get_ylim()[1] + np.ptp(a.get_ylim()) * 0.25)
        mark(a, "q < 0.001", (0.5, 0.97), align="center")
    a = add(
        p,
        r[2],
        "Same project",
        "verse_gap",
        "Difference in IFN correlations with ileal myeloid versus epithelial cells for 61 participants whose samples also shared a project identifier. Bars show paired bootstrap intervals. Blood source M, myeloid cells. T, T cells.",
        (8, 8, 3, 10.5),
    )
    pin(a, ["M", "T"])
    vzero(a)
    for j, k in enumerate(["MonoMac", "T"]):
        interval(
            a,
            j,
            rd("verse_gap")
            .query('blood==@k and subset=="Matched project"')
            .iloc[0][["diff", "lo", "hi"]],
            [RED, BLUE][j],
        )
    a.set(xlabel="Δ Spearman ρ", xlim=(-0.08, 0.97))
    a.set_xticks([0, 0.4, 0.8])
    topnote(a, "q<0.007")
    p.legs[-1][-1] += " Both estimates meet BH q < 0.007 across four centered bootstrap tests."
    a = add(
        p,
        r[3],
        "Blood T cell IFN",
        "verse",
        "Blood T cell and ileal myeloid IFN across 84 CD donors. The line is an ordinary fit with a 95% band. Red indicates inflamed and blue uninflamed ileum.",
        (11, 8, 4, 10.5),
    )
    scatterp(a, V.IFN_T_blood, V.IFN_MonoMac_ileum, col, "Blood IFN", "Ileal IFN", 0.08)
    r = panelrow(47, 46, [45, 45, 45, 48])
    endo = rd("endoscopy")
    for j, (d, y) in enumerate([(dx, key0) for dx in DX for key0 in ["pathology", "endoscopy"]]):
        n = "histology" if y == "pathology" else "endoscopy"
        a = add(
            p,
            r[j],
            d + " " + n,
            "endoscopy",
            "Serum IPSS in "
            + d
            + " compared with same-day "
            + n
            + ". Includes 36 CD and 33 UC participants with all three endpoints. One CD participant with conflicting endoscopy records is omitted. Coefficients are Spearman correlations. Each line has a pointwise 95% band.",
            (11, 8, 3.5, 10.5),
        )
        g = endo.query("dx==@d")
        scatterp(a, g.IPSS, g[y], DC[DX.index(d)], "Serum IPSS", n.title(), 0.05)
    r = panelrow(93, 53, [58, 66, 59])
    a = add(
        p,
        r[0],
        "CD families",
        "ibdome_shared",
        "Spearman correlations of each tissue program with serum IPSS and local histology. Red identifies the ten jointly associated programs after covariate adjustment. The diagonal indicates equal correlation."
        + ips,
        (13, 8, 3.8, 11),
    )

    def upper(a, d):
        a.plot([-0.8, 0.87], [-0.8, 0.87], ls="--", lw=0.75, c="black")
        a.scatter(
            Z["serum_" + d],
            Z["rho_" + d],
            s=13,
            c=np.where(Z.q_adj < 0.05, RED, BLUE),
            edgecolors="white",
            lw=0.22,
        )
        a.set(xlim=(-0.79, 0.87), ylim=(-0.84, 0.91), xlabel="Serum IPSS ρ", ylabel="Histology ρ")
        a.set_xticks([-0.6, 0, 0.6])
        a.set_yticks([-0.6, 0, 0.6])
        for k, x, y in [
            ("PF030", -0.62, -0.29 if d == "CD" else -0.34),
            ("PF003", 0.05, 0.78 if d == "CD" else 0.81),
        ]:
            v = Z[Z.feature == k].iloc[0]
            a.annotate(
                k,
                xy=(v["serum_" + d], v["rho_" + d]),
                xytext=(x - 0.05, y),
                arrowprops=dict(arrowstyle="-", lw=0.66, color="black"),
            )

    upper(a, "CD")
    key(a, ["q<0.05"], [RED], loc="lower right")
    a = add(
        p,
        r[1],
        "UC families",
        "ibdome_shared",
        "Association of UC tissue RNA with serum and histology, using the same families and colors as in CD. The inverse PF030 relationship is unadjusted. Its UC histology interval after including IPSS spans zero.",
        (13, 8, 3.8, 11),
    )
    upper(a, "UC")
    key(a, ["q<0.05"], [RED], loc="lower right")
    a = add(
        p,
        r[2],
        "After IPSS",
        "ipss_adjust",
        "Histology slopes for Epi29, the epithelial DUOX family and tissue RNA matching the three serum chemokines."
        + adjust
        + " Intervals are 95% confidence intervals.",
        (15.7, 8, 3, 11),
    )
    pin(a, ["Epi29", "DUOX", "CXCL"])
    vzero(a)
    for j, d in enumerate(DX):
        for i, k in enumerate(["tissue_score", "E_DUOX", "matched_RNA"]):
            z = rd("ipss_adjust").query("dx==@d and feature==@k").iloc[0]
            interval(a, i + (j - 0.5) * 0.35, z[["slope", "lo", "hi"]], DC[j])
    a.set(xlabel="β   q<0.010", ylim=(2.45, -1.06))
    key(a, DX, DC, n=2, loc="upper center")
    r = panelrow(146, 49, [45, 46, 46, 46])
    for j, (d, k) in enumerate(
        [("CD", "tissue_score"), ("UC", "tissue_score"), ("CD", "E_DUOX"), ("UC", "E_DUOX")]
    ):
        g = rd("ipss_resid").query("dx==@d and feature==@k")
        a = add(
            p,
            r[j],
            d + (" Epi29" if k == "tissue_score" else " DUOX"),
            "ipss_resid",
            "Residual tissue RNA against residual standardized histology. A point represents one person. Lines are ordinary regressions with pointwise 95% bands."
            + adjust,
            (12, 8, 3, 10.5),
        )
        a.scatter(g.rtissue, g.rpath, s=9, c=DC[DX.index(d)], edgecolors="white", lw=0.18)
        line(a, g.rtissue, g.rpath)
        z = rd("ipss_adjust").query("dx==@d and feature==@k").iloc[0]
        mark(a, "β " + f2(z.slope) + "  " + pnum(z.q, "q"), (0.5, 0.98), align="center")
        a.set(xlabel="Tissue residual", ylabel="Histology (SD)")
        lab(a)
        a.set_ylim(top=a.get_ylim()[1] + 0.25 * np.ptp(a.get_ylim()))
    r = panelrow(195, 52, [45, 47, 46, 45])
    a = add(
        p,
        r[0],
        "Paired sites",
        "paired_permutation",
        "Same-day colorectal minus ileal scores, Spearman correlations with corresponding histology differences, with bootstrap intervals. First two pairs are CD, third is UC. BH covers all 76 permutation tests. The PF002 score may also differ anatomically.",
        (15, 8, 3, 11),
    )
    pin(a, ["PF003", "PF007", "PF002"])
    vzero(a)
    for j, k in enumerate(["PF003", "PF007", "PF002"]):
        z = grab("paired_permutation").query("program==@k and q<.05").iloc[0]
        interval(a, j, z[["rho", "lo", "hi"]], DC[int(j == 2)])
    a.set(xlim=(-0.06, 1.06), xlabel="Site Δ ρ")
    a.set_xticks([0, 0.5, 1])
    topnote(a, "q<0.034")
    a = add(
        p,
        r[1],
        "Activity contrast",
        "activity_difference",
        "Difference in active minus inactive contrasts between UC colon and CD ileum in GSE75214. Positive effects favor larger increases in UC. All analyses adjust for three immune scores and lineage markers. Filled symbols denote BH q < 0.05 over eight contrasts. Site and diagnosis are inseparable.",
        (16, 8, 3, 11),
    )
    order = ["PF019", "PF025", "PF030", "Joint"]
    pin(a, keys(order))
    vzero(a)
    for i, k in enumerate(order):
        s = grab("activity_difference").query('model=="immune" and program==@k').iloc[0]
        interval(a, i, s[["difference", "lo", "hi"]], RED if s.difference > 0 else BLUE)
        dotq(a, s.q)
    a.set_xlabel("UC − CD (SD)")
    a.set_xticks([-2, 0, 2])
    topnote(a, "Filled q<0.05")
    for j, (dx, nm) in enumerate([("UC", "Golimumab"), ("CD", "Ustekinumab")]):
        a = add(
            p,
            r[j + 2],
            nm,
            "gut_tx_points",
            "Change from baseline in the signed four-program score. The same signs as in Fig. 6 were applied to genes standardized to the pooled baseline distribution within trial. A denotes active, Pbo placebo. Labels give paired t tests for each arm with BH correction across 40 tests. The drug versus placebo change did not reach significance. "
            + (
                "UC colon, 42 treated and 23 placebo, GSE92415 week 6."
                if dx == "UC"
                else "CD ileum, 67 treated and 39 placebo, GSE112366 week 8."
            ),
            (12, 8, 3, 8),
        )
        hzero(a)
        for b, arm in enumerate(["Active", "Placebo"]):
            g = grab("gut_tx_points").query('program=="Joint" and dx==@dx and arm==@arm')
            violin(a, b, g.change, [RED, BLUE][b])
            q = (
                grab("gut_tx_tests")
                .query('program=="Joint" and dx==@dx')
                .set_index("test")
                .loc[arm.lower(), "q"]
            )
            mark(
                a,
                ("A  " if not b else "Pbo  ") + pnum(q, "q"),
                (0.5, 0.985 - b * 0.126),
                align="center",
            )
        a.set_xticks([0, 1], ["A", "Pbo"])
        a.set_ylabel("Δ joint score")
        a.set_ylim(top=a.get_ylim()[1] + 0.39 * np.ptp(a.get_ylim()))
    writepages(p)


if __name__ == "__main__":
    S9()
