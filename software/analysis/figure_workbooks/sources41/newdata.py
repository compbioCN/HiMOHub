from sheets import *


def shared():
    x = Book(
        "Shared",
        "Joint inflammatory intensity and relative response bias",
        [
            *guide_res,
            (
                "Screen",
                "The 11 recurrent tissue programs define 55 possible pairs. Removing shared genes left 54 measurable pairs. The omitted pair was retained at P = 1 in the correction family. Source estimates are weighted equally.",
            ),
        ],
    )
    h = core("paired_replication").query("metric in ['intensity','bias']").copy()
    m = pd.DataFrame(np.nan, index=order, columns=order)
    mq = m.copy()
    for r in h.itertuples():
        i, j = sorted([order.index(r.label_1), order.index(r.label_2)])
        if r.metric == "bias":
            i, j = j, i
        m.iloc[i, j] = r.r_test
        mq.iloc[i, j] = r.q_joint if pd.notnull(r.r_test) else np.nan
    for name, t in [("A mean r", m), ("A adjusted P", mq)]:
        x.add(
            name,
            t.rename_axis("program").reset_index(),
            "Upper triangle, intensity. Lower triangle, bias. Blank entries on the diagonal and for the one ineligible program pair.",
        )
    x.add(
        "A program names",
        pd.DataFrame({"label": names, "program": order}).merge(
            catalog[["program", "program_name", "genes"]]
        ),
        "Display order and gene lists before removing genes common to a pair.",
    )
    x.add(
        "AC replication",
        h,
        "Means for discovery (train) and held-out (test) sources. A positive mean in each partition was required. The larger of two two-sided P values was adjusted over 55 comparisons per metric.",
    )
    x.add(
        "AC gene sets",
        core("contrast_genes"),
        "Shared genes removed, final program members and eligibility for all pairs.",
    )
    x.add(
        "B source means",
        core("overall_per_source"),
        "Each row is one line. delta is mean intensity correlation minus mean bias correlation across eligible pairs.",
    )
    x.add(
        "B paired tests",
        core("overall"),
        "Black lines refer to All. Paired tests across source means with adjustment over eight comparisons.",
    )
    x.add(
        "C four balances",
        h.query("metric=='bias' and q_joint<0.05"),
        "All replicated relative biases in the 55-pair screen. Intervals are for source means.",
    )
    x.add(
        "ABC source key",
        triads,
        "Source groups indexed by block. Donor codes are local to each project.",
    )
    x.add(
        "ABC source results",
        core("contrast_sources"),
        "Per-source estimates for the lineage triads. The correlation across three lineage pairs is summarized in the intensity and bias columns.",
    )
    x.add(
        "D case effects",
        core("bulk_context"),
        "Case effects by tissue and diagnosis, in study-specific standard deviations. The 144 estimable comparisons each include at least four source blocks.",
    )
    x.add(
        "DF source estimates",
        core("bulk_context_sources"),
        "Source-level case effects. use is true for the selected contrast within each source, diagnosis, tissue, pair and metric.",
    )
    x.add(
        "E branch tests",
        core("bridge"),
        "Correlations with the five tissue branches after removing shared genes and programs. Panel E displays the bias rows. All 40 tests were corrected together.",
    )
    x.add(
        "E branch sources",
        core("bridge_sources"),
        "Spearman correlations within each donor series. These were averaged within each diagnosis before analysis across diagnoses.",
    )
    x.add(
        "E retained programs",
        core("bridge_members"),
        "Programs retained per response pair and branch within each source.",
    )
    contrasts = core("bulk_head_to_head")
    q = contrasts.query('dxA=="02.02" and siteA=="Colon" and dxB=="06.01" and siteB=="Skin"').copy()
    assert len(q) == 8
    arrays = ["first", "second", "metric"]
    p = q[arrays + ["p", "q"]].copy()
    p["skin_sources"] = q.sourcesB
    p["colon_sources"] = q.sourcesA
    p["skin_minus_colon"] = -q.delta
    p["low"] = -q.high
    p["high"] = -q.low
    x.add(
        "F skin minus colon",
        p,
        "Psoriatic skin minus ulcerative colitis colon. The full screen stores the opposite order for this comparison.",
    )
    x.add(
        "F all comparisons",
        contrasts,
        "Differences are A minus B. Common sources were excluded before each two-sided Welch test. Adjustment covered 1,184 comparisons.",
    )
    x.export()


def lineage():
    x = Book(
        "Reversal",
        "Distribution of a myeloid program in blood and tissue",
        [
            (
                "Orientation",
                "Left lineage minus right lineage within donor. The cross-compartment comparison uses tissue minus blood. In B–F, the contrast is monocytes and macrophages (MonoMac) minus dendritic cells (DC) for the IL1R2 response.",
            ),
            (
                "Test",
                "Opposite signs are required. The reversal P value is the larger two-sided P value for the two lineage contrasts, or 1 if the signs match. A reversal and a change in a difference test distinct hypotheses.",
            ),
            (
                "Estimates",
                "Fields ending in low and high in the source-level screens give extreme source values. The lower and upper columns give t intervals. lo and hi give the confidence limits for the change. Donors can have profiles from multiple compartments.",
            ),
        ],
    )
    a = ori("reversal").query("eligible")
    x.add(
        "A eligible comparisons",
        a,
        "All eligible combinations of program and lineage pair. Axes show blood_mean and tissue_mean on an inverse hyperbolic sine scale. q_rev was computed across all 1,187 combinations.",
    )
    x.add(
        "AB source key",
        ori("source_key"),
        "Source groups, constituent projects and tissue groups. Sources with both compartments contributed only to the paired screen if enough donors were available.",
    )
    u = part("source_scores").query("status=='Combined'").copy()
    u.insert(
        3,
        "display_group",
        u.site.where(u.site.isin(["Blood", "Gut", "Skin", "Lung", "Gingiva"]), "Other"),
    )
    x.add(
        "B source estimates",
        u,
        "Each source is shown once. diff is the difference in mean score between the two lineages. The vertical offset used to separate points is arbitrary.",
    )
    x.add(
        "C decomposition",
        part("decomposition"),
        "Observed net change, subtype composition, within-subtype expression and unresolved fraction. Intervals use source-level jackknife variance.",
    )
    x.add(
        "C by subtype",
        part("cluster_terms"),
        "Contribution to the overall change by subtype. supported gives the proportion of source pairs with at least ten measured profiles on each side.",
    )
    x.add(
        "C all decompositions",
        ori("decomposition"),
        "The four terms were corrected separately across 1,187 comparisons per term.",
    )
    tests = ori("sensitivity")
    x.add(
        "D restrictions",
        tests.set_index("test")
        .loc[["All", "Monocytes", "Conventional DC", "No C1Q", "No leading three", "No IL1R2"]]
        .reset_index(),
        "No C1Q removes C1QB and C1QC. The leading three genes are C1QB, C1QC and DDIT4. cDC denotes conventional dendritic cells.",
    )
    x.add(
        "D complete tests",
        tests,
        "Source estimates after each restriction. Reversal and change were each adjusted over the 69 eligible comparisons.",
    )
    x.add(
        "E gene terms",
        ori("drivers"),
        "Contributions retain the multigene denominator. Gene-specific differences use two-sided Welch tests across source estimates. The 30 gene contributions sum to the original contrast.",
    )
    x.add(
        "E source terms",
        ori("gene_terms").query("test=='All'"),
        "Per-source gene terms in the monocyte and macrophage minus dendritic cell contrast. Unmeasured terms add nothing to the sum.",
    )
    x.add(
        "F paired contrast",
        part("replication"),
        "Blood and ileum from 35 paired donors. Use q_rep_two_sided for the targeted screen and q_rev for the entire paired screen.",
    )
    x.add(
        "F targeted tests",
        ori("replication").drop(columns=["p_rep", "q_rep"]),
        "Each row is a source and candidate combination. For a targeted replication require same_order and q_rep_two_sided below 0.05. Adjustment covered 29 tests across two paired sources.",
    )
    x.add(
        "F full paired tests",
        ori("paired_check"),
        "Two-sided lineage and paired change tests for all 1,392 eligible combinations. q_rev and change_q are separate correction families.",
    )
    x.add(
        "Case status",
        ori("status_interaction"),
        "Within-source case minus control comparison. q_change tests whether the lineage shift differs by case status.",
    )
    x.add(
        "Gene sets",
        ori("programs"),
        "Gene list, original identifier, program labels and sex-associated flag.",
    )
    x.export()


def spatial():
    places = ["Skin", "Lung", "Salivary gland", "Synovium", "Brain", "Intestine", "Duodenum"]

    def arranged(t):
        assert len(t) == 7
        return t.set_index("tissue").loc[places].reset_index()

    notes = [
        (
            "Measurement",
            "Δr is the difference between correlations for neighboring and more distant spots within the same section. Estimates are averaged within donor or specimen. A spot can contain more than one cell population.",
        ),
        (
            "Units",
            "The five primary groups are skin, lung, salivary gland, synovium and brain. Intestine and duodenum refer to the additional Crohn disease and celiac disease studies, respectively.",
        ),
    ]
    x = Book(
        "Spatial", "Local clustering and associations with neighboring fibroblast markers", notes
    )
    base = bind(sp("Tissue"), sp("External")).query("model=='Adjusted'")
    rep = sp("Replication").query("model=='Adjusted'")
    rank = rep.query("kind=='Within'").sort_values("q2").set_index("a")
    data = (
        base.query("kind=='Within'")
        .pivot(index="a", columns="tissue", values="mean")
        .loc[rank.index, places]
    )
    data["q2"] = rank.q2
    x.add(
        "A local clustering",
        data.rename_axis("program").reset_index(),
        "Mean Δr by primary and additional tissues. q2 tests clustering in at least two of the five primary groups. Crosses in the figure represent missing values.",
    )
    x.add(
        "B fibroblast markers",
        arranged(base.query("a=='Complement / ECM' and b=='Fibroblast'")),
        "Associations of the complement and matrix program with neighboring fibroblast markers. The P values shown in B are unadjusted.",
    )
    comp = bind(sp("Components_main"), sp("Components_external"))
    x.add(
        "C component contrast",
        arranged(comp.query("a=='Matrix minus C1Q' and b=='Fibroblast'")),
        "Difference between the associations of matrix and complement components with neighboring fibroblast markers. q values are from 75 primary or 30 intestinal tests.",
    )
    x.add(
        "DEF spot values",
        sp("Illustration"),
        "The largest Crohn disease section by spot count, GSM8674659. D uses Fibroblast_neighbors, E uses Matrix and F uses C1Q. Plot with y inverted. Color limits are −2 and +2.",
    )
    paired = sp("Skin").query("model=='Adjusted' and kind=='Between'")
    x.add(
        "G paired skin",
        paired.query("q<.05").sort_values("mean"),
        "Six pairs with q below 0.05. Differences are lesion minus nonlesional skin from the same participant.",
    )
    x.add(
        "G all pairs", paired, "All 105 pairs in the paired skin analysis. P values are two-sided."
    )
    x.add(
        "G study results",
        sp("Skin_sources").query("model=='Adjusted' and kind=='Between'"),
        "Paired analyses by study.",
    )
    x.add(
        "Recurrence",
        rep,
        "Partial conjunction tests for recurrence in at least two, three, four or five groups. Separate adjustment by number of groups and by within-program, between-program or marker comparison.",
    )
    x.add(
        "Program estimates",
        base,
        "All primary and intestinal analyses. Assay coverage and sample size determine eligibility for individual tests.",
    )
    x.add(
        "Components",
        comp,
        "All component tests in primary and intestinal sets. Correction is separate across the two sets.",
    )
    x.add(
        "Heterogeneity",
        sp("Heterogeneity"),
        "Welch tests among tissues. Adjustment was applied within each comparison type.",
    )
    x.add(
        "Component comparisons",
        sp("Component_contrasts"),
        "All 10 pairwise tissue differences for the matrix versus complement comparison.",
    )
    x.add(
        "Pair definitions",
        sp("Pair_definitions"),
        "Programs after removing shared genes. Each pair has its own two lists.",
    )
    x.add("Marker definitions", sp("Marker_definitions"), "Gene lists for the cell marker sets.")
    x.add(
        "Component definitions",
        sp("Components"),
        "Definitions for complement and matrix components.",
    )
    x.add(
        "Study scope",
        sp("Scope"),
        "Primary analyses include groups labeled lesion or disease. Paired comparisons also include the reference groups in skin.",
    )
    x.export()
    x = Book("C1Q", "C1Q transcripts and the IL1R2 program near fibroblast markers", notes)
    link = bind(sp("Link_Sites"), sp("Link_External"))
    for tab, source, term in [
        ("A complement", comp, "C1Q"),
        ("B two genes", link, "C1QB and C1QC"),
        ("C full program", link, "IL1R2 panel"),
        ("D difference", link, "Full minus reduced"),
    ]:
        x.add(
            tab,
            arranged(source[(source.a == term) & (source.b == "Fibroblast")]),
            "Δr for "
            + term
            + ". The difference in D contrasts the full 30-gene set with the set lacking C1QB and C1QC.",
        )
    x.add(
        "A all comparisons",
        comp,
        "Primary and intestinal tests corrected separately across 75 and 30 component tests.",
    )
    x.add(
        "BCD all comparisons",
        link,
        "The correction families include the reduced program. Primary and intestinal sets were corrected separately across 20 and 8 tests.",
    )
    x.add(
        "BCD recurrence",
        sp("Link_Recurrent"),
        "Replication in the five primary groups. The separate intestinal studies did not enter the replication screen.",
    )
    x.add(
        "Component definitions", sp("Components"), "Gene lists including C1QA, C1QB and C1QC for A."
    )
    x.add(
        "Gene sets",
        sp("Link_definitions"),
        "Gene lists for B–D. For D, subtract the reduced program association from the full program association.",
    )
    x.add(
        "Marker genes",
        sp("Marker_definitions"),
        "Cell marker definitions, including the fibroblast score.",
    )
    x.add(
        "Study scope",
        sp("Scope"),
        "Primary analyses include groups labeled lesion or disease. The two intestinal cohorts were additional analyses.",
    )
    x.export()


def outcomes():
    x = Book(
        "Regional",
        "Regional injury, circulating responses and clinical outcomes",
        guide_res
        + [
            (
                "Orientation",
                "Panels A and B regress injury on two expression scores. In Extended Data Fig. 8A the program score is the outcome. The coefficients answer different questions.",
            ),
            (
                "Repeated use",
                "Subsets vary across panels. Blood pairing is required in C and D but not in E. Matched sites over time and matched measurements across compartments are distinct designs.",
            ),
        ],
    )
    x.add(
        "AB injury slopes",
        core("regional_injury"),
        "Within-visit associations of regional histological injury with intensity and bias. Adjustment covers the 16 slopes across both cohorts.",
    )
    x.add(
        "AB magnitude tests",
        core("local_magnitude"),
        "Minus and plus refer to the difference and sum of the two coefficients. The larger P value across both signs and both studies, with positive direction required, gives both_p. Use both_q for the four joint tests.",
    )
    x.add(
        "CD gut and blood",
        core("paired_blood"),
        "Standardized blood coordinate regressed on the two corresponding gut coordinates, adjusting for activity and study covariates. Baseline MSCCR and GSE100833 estimates are plotted. The adjustment family includes follow-up.",
    )
    x.add(
        "CD gene panel check",
        core("matched_gene_panels"),
        "Refitting the MSCCR models with genes measured in GSE100833.",
    )
    x.add(
        "E concordance",
        core("stability"),
        "Spearman correlations and their paired differences across sites and time points. The figure shows the IFN and ICAM1 program pair. Intervals use 2,500 participant bootstrap draws.",
    )
    out = core("clinical_bulk")
    order = [
        "Ileal SES-CD",
        "Mayo",
        "Inflamed biopsy",
        "CRP",
        "Low FEV1",
        "SLEDAI",
        "CDAI",
        "Healing at week 8",
        "Response at week 6",
        "Response at week 8",
        "ACR response at day 15",
    ]
    out.insert(0, "heatmap_row", out.endpoint.map({k: i + 1 for i, k in enumerate(order)}))
    out.insert(
        1,
        "heatmap_column",
        [
            1 + pairnames.index((w["first"], w["second"])) + 4 * (w["metric"] == "bias")
            for _, w in out.iterrows()
        ],
    )
    out = out.sort_values(["heatmap_row", "heatmap_column"])
    assert out.heatmap_row.nunique() == 11 and out.heatmap_column.nunique() == 8 and len(out) == 88
    x.add(
        "F clinical associations",
        out,
        "Standardized clinical outcome slopes. The 11 endpoints include disease measures and post-treatment responses. See the column n for each denominator. One family of 88 tests.",
    )
    x.add(
        "F clinical panels",
        core("clinical_panels"),
        "Genes retained in the endpoint-specific series.",
    )
    x.add(
        "F follow-up",
        core("early_treatment"),
        "Comparison of GSE80060 baseline and day 3 scores. These are separate from the baseline association with a day 15 endpoint.",
    )
    x.add(
        "ABC gene sets",
        bl("coverage"),
        "Intestinal and blood score definitions for IBDome, MSCCR and GSE100833.",
    )
    x.add(
        "Study links",
        accessions()[lambda d: d.analysis.str.contains("Fig. 8", regex=False)],
        "Public studies used for the regional, circulating and clinical analyses.",
    )
    x.export()


def line_data(d):
    # Use only coefficient summaries and aggregate second moments for export.
    G, B, Dose, C = pd.read_pickle(N / "blood/private/scores.pkl")["MSCCR"]
    M = np.c_[np.ones(len(C)), C]

    def residual(v):
        a = v.rank()
        y = ((a - a.mean()) / a.std(ddof=0)).to_numpy()
        return y - M @ np.linalg.lstsq(M, y, rcond=None)[0]

    z = residual(Dose)
    xx = np.linspace(z.min(), z.max(), 101)
    data = []
    summary = []
    groups = []
    assert len(z) == 472
    for k in ["IFN response", "S100 response"]:
        b = d.query("program==@k and outcome=='Gut minus blood'").iloc[0]
        y = residual(G[k]) - residual(B[k])
        assert np.isclose(z @ y / (z @ z), b.beta)
        summary.append([k, len(z), z @ z, z @ y, y @ y, b.beta, b.lo, b.hi, b.p, b.q])
        for v in xx:
            y0 = b.lo * v
            y1 = b.hi * v
            data.append([k, v, b.beta * v, min(y0, y1), max(y0, y1)])
        for i, ids in enumerate(np.array_split(np.argsort(z), 10), 1):
            groups.append([k, i, len(ids), z[ids].mean(), y[ids].mean(), y[ids].std(ddof=1)])
    return (
        pd.DataFrame(data, columns=["program", "adjusted_rank", "fit", "lower", "upper"]),
        pd.DataFrame(
            summary,
            columns=[
                "program",
                "people",
                "sum_x2",
                "sum_xy",
                "sum_y2",
                "beta",
                "lo",
                "hi",
                "p",
                "q",
            ],
        ),
        pd.DataFrame(
            groups, columns=["program", "rank_group", "people", "mean_x", "mean_y", "sd_y"]
        ),
    )


def blood():
    x = Book(
        "Blood",
        "Regional injury, intestinal RNA, blood RNA and serum proteins",
        [
            (
                "Interpretation",
                "A models gene program scores as a function of regional injury. B uses mean histological grade at the participant level. C and D estimate how the slopes for gut and blood differ. E includes a distinct reference measure of injury in GSE100833.",
            ),
            (
                "Participant plots",
                "Individual records are excluded. The lines, bands and sufficient cross-products for the slopes are provided, together with descriptive results for ten groups ranked by the horizontal variable. Original point clouds require the paired input data.",
            ),
        ],
    )
    h = bl("estimates")
    g = bl("conjunction")
    A = h.query("family=='regional'")
    B = h.query("family=='burden'")
    x.add(
        "A regional slopes",
        A,
        "The displayed programs are marked Replicated in the coordination column. Slopes are per unit of normalized injury.",
    )
    x.add(
        "B compartment slopes",
        B,
        "The displayed programs are marked Replicated. Both compartments and the within-person differences use the same 472 participants. Tests in B, C and D belong to a single family.",
    )
    lin, stat, group = line_data(B)
    x.add(
        "CD summary",
        stat,
        "After covariate adjustment, x is the rank of mean histological grade and y is the ranked intestinal score minus the ranked blood score. Slope equals sum_xy divided by sum_x2.",
    )
    x.add(
        "CD line and band",
        lin,
        "Fitted differences over the range of adjusted ranks. Lower and upper represent the interval for the slope multiplied by the adjusted rank, ordered at each value.",
    )
    x.add(
        "CD grouped ranks",
        group,
        "Additional descriptive summaries of the adjusted coordinates, by ordered groups of 47 or 48 participants. The fitted slopes use all individual measurements.",
    )
    x.add(
        "CD program differences",
        h.query("family=='interaction'"),
        "The IFN and S100 comparison uses the row with program IFN response and outcome S100 response.",
    )
    x.add(
        "E joint screen",
        g,
        "Seven criteria had to be met together. supported selects the five displayed programs. All 85 programs were included in the adjustment.",
    )
    x.add(
        "E shown estimates",
        h[
            (h.program.isin(g[g.supported].program))
            & (
                (h.study == "MSCCR") & (h.family == "burden")
                | (h.study == "GSE100833 baseline") & (h.family == "external_burden")
            )
            & h.outcome.eq("Gut minus blood")
        ],
        "Gut minus blood coefficients for both cohorts at baseline. Confidence limits and q values are specific to each series.",
    )
    x.add(
        "F serum tests",
        h.query("family=='serum_omitting_target'"),
        "Base includes age, sex, diagnosis, center and ileal sampling. Activity also includes tissue injury. The RNA transcript encoding the serum protein was excluded.",
    )
    x.add(
        "Full tests",
        h,
        "All underlying tests grouped by adjustment family, including follow-up and alternative serum analyses.",
    )
    x.add(
        "Adjustment families",
        bl("families"),
        "Number of tests and programs in each family of coefficients. The seven-way joint comparison was corrected separately across 85 programs.",
    )
    x.add("Gene sets", bl("coverage"), "Genes available in each study panel.")
    x.add(
        "Study links",
        accessions()[lambda d: d.analysis.str.contains("Extended Data Fig. 8", regex=False)],
        "The two MSCCR accessions refer to the same registry.",
    )
    x.export()


if __name__ == "__main__":
    import argparse

    tasks = {f.__name__: f for f in (shared, lineage, spatial, outcomes, blood, maps)}
    parser = argparse.ArgumentParser(description="Build one or more figure workbooks source workbooks")
    parser.add_argument(
        "tasks",
        nargs="*",
        help="shared, lineage, spatial, outcomes, blood or maps (all by default)",
    )
    for name in parser.parse_args().tasks or tasks:
        if name not in tasks:
            parser.error(f"Unknown workbook task {name}")
        tasks[name]()
