"""Generate the figure and supplementary workbooks from the aggregate TSVs. Pass one or more of reg, spatial, organ, fig8 and sup."""

from pathlib import Path
import os, sys, re, math, json
import pandas as pd, numpy as np
from scipy.stats import false_discovery_control, t
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.hyperlink import Hyperlink, HyperlinkList
from openpyxl.styles import NamedStyle
from openpyxl.worksheet.dimensions import ColumnDimension
from openpyxl.worksheet.views import SheetView
from openpyxl.worksheet.filters import AutoFilter

H = Path(__file__).resolve().parent
R = Path(os.environ.get("HIMO_STUDY_ROOT", H.parents[1]))
P = R / "HiMOHub_step37"


def read(s):
    return pd.read_table(P / (s + (".tsv" if not s.endswith(".gz") else "")))


def new(s):
    return pd.read_table(R / "HiMOHub_step38" / (s + ".tsv"))


def bh(d, n, p="p", q="q"):
    v = d.dropna(subset=[p])
    assert len(v) == n and d[q].notna().sum() == n, (n, len(v), q)
    np.testing.assert_allclose(
        false_discovery_control(v[p].values), v[q].values, rtol=1e-6, atol=1e-13
    )


def assert_close(x, y):
    np.testing.assert_allclose(x, y, atol=1e-8, rtol=1e-6, equal_nan=True)


def anon(x):
    return pd.factorize(x, sort=False)[0] + 1


class Book:
    def __init__(self, name, title, notes):
        self.name = name
        self.wb = w = Workbook(write_only=True)
        w.properties.creator = "HiMOHub"
        w.properties.title = title
        self.guide = w.create_sheet("Guide")
        self.notes = [("Content", title), *notes]
        self.count = {}
        for k, fg, bg, fmt in [
            ("head", "000000", "BDD9EA", "General"),
            ("link", "184F78", None, "General"),
            ("text", "000000", None, "General"),
            ("wrap", "000000", None, "General"),
            ("num", "000000", None, "0.000000"),
            ("small", "000000", None, "0.00000E+00"),
        ]:
            ns = NamedStyle(
                name="hi_" + k,
                font=Font(
                    name="Arial",
                    size=10,
                    color=fg,
                    bold=k == "head",
                    underline="single" if k == "link" else None,
                ),
                number_format=fmt,
                alignment=Alignment(vertical="center", wrap_text=k in ["wrap", "head"]),
            )
            if bg:
                ns.fill = PatternFill("solid", fgColor=bg)
            w.add_named_style(ns)

    def tab(self, name, df, note="", guide=False):
        assert len(df) > 0 and len(name) <= 31 and df.columns.is_unique and name not in self.count
        self.count[name] = [len(df), len(df.columns)]
        ws = self.guide if guide else self.wb.create_sheet(name)
        ws.sheet_view.showGridLines = True
        ws.sheet_properties.pageSetUpPr.fitToPage = True
        ws.sheet_properties.tabColor = (
            "276D9F" if guide else ("539984" if re.match("^[A-I]([ _–-]|$)", name) else "8AB6D6")
        )
        ws.freeze_panes = "B2"
        ws.sheet_format.defaultRowHeight = 16
        ws.row_dimensions[1].height = 26
        if not guide:
            self.notes.append((name, note + " (" + format(len(df), ",") + " rows)"))
            ws.auto_filter.ref = "A1:" + get_column_letter(len(df.columns)) + str(len(df) + 1)
        for i, col in enumerate(df.columns):
            width = (
                [27, 110][i]
                if guide
                else max(
                    len(col) + 3,
                    16,
                    min(55, max(df[col].head(250).astype("string").fillna("").str.len()) + 3)
                    if df[col].dtype == "object"
                    else 0,
                )
            )
            ws.column_dimensions[get_column_letter(i + 1)].width = width

        def cell(v, j, i, header=False):
            if v is None or pd.isna(v):
                return None
            if isinstance(v, np.generic):
                v = v.item()
            if isinstance(v, float):
                assert math.isfinite(v), (name, v)
            if isinstance(v, str):
                assert len(v) < 32767 and not re.search(r"/(?:home/|storage/|tmp/)|GSM\d+_", v), (
                    name,
                    v[:80],
                )
            c = WriteOnlyCell(ws, value=v)
            if isinstance(v, str):
                c.data_type = "s"
            k = "head" if header else ("wrap" if guide else "text")
            if not header and isinstance(v, str) and v.startswith("https://"):
                k = "link"
                c.row = i
                c.column = j
                c.hyperlink = v
            elif not header and isinstance(v, float):
                k = "small" if 0 < abs(v) < 0.001 else "num"
            c.style = "hi_" + k
            return c

        if guide:
            for i, (k, v) in enumerate(df.itertuples(index=False, name=None), 2):
                ws.row_dimensions[i].height = max(31, 17 * math.ceil(len(v) / 90) + 7)
        ws.append([cell(v, j, 1, True) for j, v in enumerate(df.columns, 1)])
        for i, row in enumerate(df.itertuples(index=False, name=None), 2):
            ws.append([cell(v, j, i) for j, v in enumerate(row, 1)])

    def done(self):
        self.tab(
            "Guide",
            pd.DataFrame(self.notes, columns=["Item or worksheet", "Contents and interpretation"]),
            guide=True,
        )
        file = H / (self.name + ".xlsx")
        self.wb.save(file)
        (H / (self.name + ".json")).write_text(json.dumps(self.count))
        print(file.name, sum(v[0] for v in self.count.values()), file.stat().st_size, flush=True)


stats = (
    "Statistics",
    "p denotes a two-sided P value unless otherwise specified. q is a Benjamini–Hochberg (BH) adjusted P value. lo and hi give the bounds of the 95% confidence interval. Blank cells indicate unavailable or inapplicable values.",
)


def reg():
    b = Book(
        "EDFig5",
        "Extended Data Fig. 5 | Promoter accessibility and genetic associations",
        [
            stats,
            (
                "A and B",
                "Rheumatoid arthritis synovium, GSE243917. Pair numbers link cells from the same participant within this workbook. Each score is the mean promoter percentile. The IFN and S100 panels include 21 and 20 promoters, respectively.",
            ),
            (
                "A and B tests",
                "Two-sided exact paired sign-flip tests with 95% t intervals. BH covers 264 individual program tests and six between-program differences separately. Positive differences indicate higher myeloid scores.",
            ),
            (
                "C",
                "IBDverse ileal enterocytes. Three genes share a lead variant. q uses p_model across 61,115 interaction tests. nominal and adjusted are separate values supplied with the original results. Intervals are approximate Wald intervals.",
            ),
            (
                "D",
                "H4 is the posterior probability of a shared signal. A qualifying context has H4 ≥ 0.8, GWAS P < 5 × 10⁻⁸, author-adjusted eQTL value < 0.05 and agreement of the eQTL lead with the matched summary. NXPE1 and NXPE4 share a GWAS lead variant.",
            ),
            (
                "Phenotypes",
                "IBD, inflammatory bowel disease. CD, Crohn’s disease. UC, ulcerative colitis. Source links are in Supplementary Table 5.",
            ),
        ],
    )
    r = pd.read_excel(P / "regulation/Source_data_Regulation.xlsx", sheet_name=None)
    a = r["A paired scores"].drop(columns="sample")
    d = r["B paired differences"]
    codes = {v: i for i, v in enumerate(pd.concat([a.donor, d.donor]).unique(), 1)}
    for y in [a, d]:
        y.donor = y.donor.map(codes)
    assert len(a) == 20 and a.donor.nunique() == 10
    assert_close(d["S100 inflammatory response"] - d["Interferon response"], d.interaction)
    b.tab(
        "A paired scores",
        a,
        "Paired promoter scores by donor number and lineage. job identifies the myeloid or T cell library.",
    )
    b.tab("A statistics", r["A statistics"], "Myeloid minus T cell percentile differences.")
    b.tab(
        "B paired differences",
        d,
        "Myeloid minus comparator percentile differences. interaction is S100 minus IFN.",
    )
    b.tab("B statistics", r["B statistics"], "Between-program differences by comparator lineage.")
    b.tab(
        "C interactions",
        r["C interactions"],
        "Genotype by inflammation interactions for APOA1, APOA4 and APOC3.",
    )
    b.tab("D max H4", r["D max H4"], "Maximum H4 for each displayed gene and trait.")
    b.tab(
        "D qualifying contexts",
        r["D qualifying contexts"],
        "All qualifying contexts before collapsing to one row per gene and trait.",
    )
    s = read("regulation/lineage_effect")
    bh(s[s.signature != "interaction"], 264)
    bh(s[s.signature == "interaction"], 6)
    b.tab(
        "Lineage tests",
        s,
        "All synovial contrasts. The six rows labeled interaction test S100 minus IFN.",
    )
    for f, name, note in [
        ("lineage_all_promoters", "All promoters", "Percentiles among all accessible promoters."),
        (
            "lineage_balanced_depth",
            "Balanced depth",
            "Promoter libraries resampled to equal depth, using all accessible promoters.",
        ),
        (
            "lineage_balanced_panel",
            "Balanced panel",
            "Promoter libraries resampled to equal depth, using the original panel.",
        ),
    ]:
        v = read("regulation/" + f)
        bh(v, 6)
        b.tab(name, v, note + " BH over six lineage contrasts.")
    s = read("regulation/atac_condition")
    bh(s, 1176)
    b.tab(
        "ATAC conditions",
        s,
        "Separate condition comparisons across eight data sources. BH over 1,176 tests across all 19 comparisons.",
    )
    b.tab(
        "ATAC coverage",
        read("regulation/atac_coverage"),
        "Program genes assayed and eligible for the condition comparisons.",
    )
    b.tab(
        "Colocalization",
        read("regulation/coloc_candidates"),
        "Reported candidate contexts. strict_support identifies contexts satisfying the criteria for D.",
    )
    b.tab(
        "Gene evidence",
        read("regulation/gene_bridge"),
        "Gene-level evidence from accessibility and IBDverse summary statistics. Genetic and chromatin cohorts are distinct.",
    )
    x = read("regulation/interaction_rescored.tsv.gz")
    bh(x, 61115, "p_model")
    b.tab(
        "All interaction tests",
        x.drop(columns=["archive"]),
        "Full BH family for C, including non-significant interaction results.",
    )
    b.done()


def spatial():
    b = Book(
        "EDFig6",
        "Extended Data Fig. 6 | Spatial RNA and immunofluorescence neighborhoods",
        [
            stats,
            (
                "A–D",
                "The primary comparison uses 80,197 spots in 77 sections from 57 donor or specimen units with a lesion or disease label. Skin includes paired reference sections in D. The RNA map is an illustrative section.",
            ),
            (
                "E–I",
                "Immunofluorescence used three independent datasets. CD45-high and CD45-low denote the top and bottom quartiles. Near and far correspond to neighbor ranks 1–6 and 19–24. Colon I, GSE234713. Colon II, GSE283625. Skin, GSE314158.",
            ),
            (
                "Units",
                "Pair and record numbers are anonymous and local to this workbook. Spatial RNA and fluorescence samples were analyzed separately. Source links are in Supplementary Table 5.",
            ),
        ],
    )
    for fname, n, note in [
        (
            "sites",
            60,
            "A and B. Near minus distant correlation by lineage, program and site. Mean contrasts tested against zero by t test. BH over 60 tests.",
        ),
        (
            "across_sites",
            12,
            "A and B. Welch one-way ANOVA across the five sites. BH over 12 upper-tail F tests.",
        ),
        (
            "skin_pairs",
            12,
            "D. Paired t tests of lesion minus reference. BH over all 12 pairs of lineage and program.",
        ),
        ("differential", 30, "Within-site S100 minus IFN contrasts. BH across 30 tests."),
    ]:
        f = read("spatial/" + fname)
        bh(f, n)
        b.tab(fname, f, note)
    for tag, cols, note in [
        (
            "RNA_map",
            ["myeloid_neighbors", "IFN", "S100"],
            "C. Visium coordinates and RNA residuals from a single section.",
        ),
        (
            "IF_map",
            ["CD45", "CD68", "PanCK"],
            "E. Cell coordinates and fluorescence from one field in a separate specimen.",
        ),
    ]:
        x = read("spatial/" + tag)
        for c in cols:
            x["z_" + c] = (x[c] - x[c].mean()) / x[c].std(ddof=0)
        b.tab(
            tag,
            x,
            note
            + " Values with prefix z_ are standardized within the displayed map. Color limits are −2 and +2.",
        )
    u = read("spatial/units")
    u = u[u.tissue.eq("Skin")].copy()
    u["unit"] = anon(pd.MultiIndex.from_frame(u[["study", "unit"]]))
    z = []
    arr = []
    for c, p in [("Myeloid", "IFN"), ("Myeloid", "S100"), ("T cell", "IFN")]:
        v = u[(u.lineage == c) & (u.program == p)]
        a = v.pivot(index=["study", "unit"], columns="group", values="gap").dropna(
            subset=["lesion", "reference"]
        )
        assert len(a) == 21
        z.append(
            v[
                v.unit.isin(a.index.get_level_values("unit"))
                & v.group.isin(["lesion", "reference"])
            ][["study", "unit", "group", "lineage", "program", "gap", "tissue"]]
        )
        for g in ["lesion", "reference"]:
            y = a[g]
            m = y.mean()
            hw = t.ppf(0.975, len(y) - 1) * y.std(ddof=1) / np.sqrt(len(y))
            arr.append([c, p, g, len(y), m, m - hw, m + hw])
    b.tab(
        "D means",
        pd.DataFrame(arr, columns=["lineage", "program", "group", "n", "mean", "lo", "hi"]),
        "D. Group means with 95% t intervals. For paired tests, see skin_pairs.",
    )
    b.tab(
        "units",
        pd.concat(z),
        "D. Anonymous within-participant contrasts for the three displayed comparisons. gap is the difference between near and far correlations.",
    )
    f = read("spatial/IF_ranks")
    for k, g in f.groupby("distance"):
        bh(g, 6)
    b.tab(
        "IF_ranks",
        f,
        "F. delta is the difference between near and distant log2 contrasts. t tests with BH within each set of six. The near and far estimates are also shown.",
    )
    s = read("spatial/IF_specimens")
    s.record = anon(pd.MultiIndex.from_frame(s[["project", "record"]]))
    assert s.record.nunique() == 24
    b.tab(
        "IF_specimens",
        s,
        "F–I. Upper minus lower CD45 quartile contrast by record and condition. Average repeated measurements for a record within project and target.",
    )
    d = s.groupby(["project", "target", "record"], as_index=False)[["near", "far", "delta"]].mean()
    assert_close(
        d.groupby(["project", "target"]).delta.mean().sort_index(),
        f[f.distance == "delta"].set_index(["project", "target"])["mean"].sort_index(),
    )
    b.tab(
        "GHI pairs",
        d[(d.target != "PanCK")],
        "G–I. Within-unit near and distant marker contrasts after averaging repeated measurements.",
    )
    b.tab(
        "RNA_scope",
        read("spatial/RNA_scope"),
        "All processed sections, including comparators. Some units occur in multiple conditions. Use the lesion and disease rows for the primary analysis.",
    )
    b.tab("genes", read("spatial/genes"), "RNA program and marker genes.")
    b.tab(
        "RNA_distance",
        read("spatial/RNA_distance"),
        "Site-level means at each distance and supplementary signed-rank tests.",
    )
    b.tab(
        "IF_signed_rank",
        read("spatial/IF_signed_rank"),
        "Supplementary signed-rank tests of the six fluorescence contrasts.",
    )
    b.done()


def organ():
    b = Book(
        "Fig7",
        "Figure 7 | Tissue differences in program rankings and expression at matched cluster weights",
        [
            stats,
            (
                "Source sets",
                "Matched denotes the donor-based set, with 26 sources and 954 source-specific donor codes. Additional denotes the 33 pooled sources. These are the training and test sets, respectively, for the main reconstruction. Accession links are in Supplementary Table 5.",
            ),
            (
                "Lineages",
                "MonoMac denotes monocytes and macrophages. T denotes T cells. The 59 named clusters were selected from the atlas of 23,031,807 profiles.",
            ),
            (
                "Uncertainty",
                "For D–G, two-sided Wald tests and normal intervals used a delete-one-source jackknife stratified by tissue and source set. A source may contribute to many pairs. Pairs are not independent replicates.",
            ),
            (
                "Matching",
                "Observed scores use the original weights. Common scores use equalized cluster weights within pairs. At least 10% shared weight was required for the plotted tests and at least 20 programs were required in E. Epithelial sources lacked sufficient overlap across all tissue comparisons.",
            ),
            (
                "Alternative fits",
                "reverse exchanges the source sets. no_epithelium omits epithelial programs. merge_names combines clusters with matching names.",
            ),
        ],
    )
    p = read("organ/transfer_pairs").query('mode=="main"').copy()
    p.insert(0, "panel", p.lineage.map({"Epithelial": "A", "MonoMac": "B", "T": "C"}))
    p.insert(4, "overlap_percent", 100 * p.overlap)
    b.tab(
        "ABC overlap",
        p,
        "Mean weight overlap between sources as a percentage and a fraction. Diagonal values compare different sources in the same tissue.",
    )
    d = read("organ/transfer")
    bh(d, 60, "p", "q60")
    b.tab(
        "D reconstruction",
        d.query('mode=="main" and statistic in ["observed","mixture","remaining"]'),
        "Difference in mean Spearman correlations within and across tissues. mixture is the prediction from weights. remaining is the residual. q60 covers 60 tests, excluding descriptive predictions.",
    )
    s = read("organ/support")
    bh(s, 26)
    b.tab(
        "E matching",
        s.query("min_mass==0.1"),
        "Within-tissue minus across-tissue correlation at original and equalized weights. BH across 26 aggregate contrasts.",
    )
    x = read("organ/support_programs")
    bh(x, 963)
    a = x[
        (x.lineage.eq("MonoMac") & x.program.eq("S100 response"))
        | (x.lineage.eq("T") & x.program.eq("ADAM12 / IL23R"))
    ].copy()
    assert len(a) == 12
    a.insert(0, "figure_panel", np.where(a.lineage.eq("MonoMac"), "F", "G"))
    k = a.lineage.eq("MonoMac") & a.left.eq("Gut") & a.right.eq("Lung")
    for l, r in [("left", "right"), ("sources_left", "sources_right")]:
        a.loc[k, [l, r]] = a.loc[k, [r, l]].to_numpy()
    a.loc[k, ["observed", "common"]] = -a.loc[k, ["observed", "common"]]
    a.loc[k, ["lo", "hi"]] = -a.loc[k, ["hi", "lo"]].to_numpy()
    assert (a.lo <= a.common).all() and (a.common <= a.hi).all()
    b.tab(
        "FG matched scores",
        a,
        "Left minus right tissue. common gives the plotted difference. Intervals and tests refer to equalized weights. BH over 963 program contrasts.",
    )
    b.tab(
        "Reconstruction tests",
        d,
        "All fit modes. attenuation is the observed minus residual contrast. error_reduction is the relative decrease in mean squared error from the training mean.",
    )
    c = read("organ/transfer_contrasts")
    bh(c, 36, "p", "q36")
    b.tab("Lineage contrasts", c, "First minus second lineage. BH over 36 contrasts.")
    b.tab(
        "Matching tests",
        s,
        "All thresholds for aggregate matching. min_mass is the minimum proportion of shared cluster weight.",
    )
    b.tab(
        "Program tests",
        x,
        "All 963 contrasts in the original tissue order. The lung versus gut comparison in F reverses this order.",
    )
    b.tab(
        "Source pairs",
        read("organ/coverage"),
        "Number of eligible pairs by tissue combination at each threshold. G, gut. L, lung. S, skin.",
    )
    b.tab(
        "Error by program",
        read("organ/transfer_programs"),
        "Mean squared error using training means or predicted mixtures.",
    )
    b.tab(
        "Predicted scores",
        read("organ/transfer_predictions").query('mode=="main"'),
        "Held-out scores. centered_residual equals the observed score minus the predicted deviation from baseline.",
    )
    b.tab(
        "Partition",
        read("organ/partition_summary"),
        "Signed projections of composition, within-cluster expression and insufficiently supported terms. min_n sets the minimum profile count on each side.",
    )
    b.tab(
        "Partition by program",
        read("organ/partition_programs"),
        "Program-level decomposition and source jackknife standard errors.",
    )
    b.tab(
        "Programs", read("organ/programs"), "Short labels, full program names and gene membership."
    )
    b.tab("Clusters", read("organ/clusters"), "Atlas cluster names and lineages.")
    b.tab(
        "Sources",
        read("organ/sources"),
        "Source groups and constituent projects. Donor codes are tallied per source, where available.",
    )
    b.done()


def fig8():
    b = Book(
        "Fig8",
        "Figure 8 | Tissue protein changes and the correspondence between intestinal RNA and serum proteins",
        [
            stats,
            (
                "A",
                "Skin, 5 psoriatic lesions and 5 healthy controls. Gut, 17 untreated ulcerative colitis cases and 15 healthy controls. both denotes proteins that passed both screens and changed in the same direction.",
            ),
            (
                "Skin screen",
                "The skin screen required S2 membership, reported T(l,h) < 0.05 and a ratio ≥1.5 or ≤1/1.5. skin_reported_T_LH is an author-reported test value of uncertain adjustment status. skin_extra_BH applies an additional BH adjustment to all 899 reported values as a sensitivity check.",
            ),
            (
                "Gut screen",
                "gut_author_hit denotes the published significance flag. stricter_BH marks shared hits that also passed the additional skin adjustment. The two screens use separate criteria.",
            ),
            (
                "B",
                "Study groups combine contrasts with shared controls. Duplicate transcript features use median effects within contrasts. Effects are averaged within study groups. Blank entries have no estimate.",
            ),
            (
                "C and D",
                "The same mucosal proteome ratios are compared with two sets of RNA injury slopes. Correlations use genes as the units. IBDome and MSCCR contributed 50 and 451 participants, respectively.",
            ),
            (
                "E and F",
                "One visit from each of 156 IBDome participants, including 104 with Crohn’s disease and 52 with ulcerative colitis. The covariates were diagnosis, age, sex, center, ileal biopsy fraction and injury. The tissue programs exclude matched serum targets and IDO1.",
            ),
            ("Sources", "Supplementary Table 5 lists public study links and tissue contrasts."),
        ],
    )
    a = read("skinprotein/shared_tissue")
    assert len(a) == 498 and a.both.sum() == 15 and a.stricter_BH.sum() == 11
    bh(a, 250, "sign_p", "sign_q")
    a.insert(1, "skin_log2_ratio", np.log2(a.skin_fc))
    a.insert(2, "gut_log2_ratio", np.log2(a.gut_fc))
    b.tab(
        "A protein ratios",
        a.drop(columns=["sign_p", "sign_q", "positive_RNA"]),
        "All 498 proteins with one unambiguous gene assignment per dataset. fc indicates an untransformed abundance ratio. Axis values are log2 ratios.",
    )
    v = new("fig8/panel_b")
    key = new("fig8/panel_b_key")
    assert len(v) == 15 and set(v.gene) == set(a[a.both].gene)
    x = read("skinprotein/rna_by_block").merge(
        key[["column", "block_id"]].drop_duplicates(), on="block_id", validate="m:1"
    )
    q = x.pivot(index="gene", columns="column", values="effect").reindex(
        index=v.gene, columns=v.columns[1:]
    )
    assert_close(v.iloc[:, 1:].values, q.values)
    tests = a[["gene", "both", "positive_RNA", "sign_p", "sign_q"]]
    b.tab(
        "B RNA effects",
        v.merge(tests, on="gene", validate="1:1"),
        "Columns follow the order of the plotted heatmap. Colors show the sign of the group mean. sign_q uses all 250 eligible genes.",
    )
    b.tab(
        "B RNA key",
        key,
        "The 16 RNA groups contain 17 study contrasts. Skin 8 includes two accessions. n1 and n0 refer to group1 and group0, respectively.",
    )
    b.tab(
        "B sign tests",
        tests.dropna(subset=["sign_p"]),
        "Exact two-sided binomial tests of direction for all genes with nonzero RNA estimates in all 16 groups. BH across 250 genes.",
    )
    b.tab(
        "B all group estimates",
        x,
        "RNA effects and effect percentile ranks for the full protein overlap set where RNA was available.",
    )
    y = read("gutprotein/rna_protein")
    z = y[y.program.eq("S100") & y.log2.notna()].copy()
    assert len(z) == 12
    b.tab(
        "CD gene estimates",
        z.drop(columns=["IBDome_q", "MSCCR_q"]),
        "IBDome_estimate and MSCCR_estimate are the RNA slopes in C and D. log2 is the shared log2 mucosal protein ratio.",
    )
    c = read("gutprotein/concordance")
    bh(c, 4)
    b.tab(
        "CD correlations",
        c,
        "Spearman correlations based on 200,000 two-sided gene permutations. BH across four comparisons.",
    )
    b.tab(
        "CD all members",
        y.drop(columns=["IBDome_q", "MSCCR_q"]),
        "All IFN and S100 program genes. Missing ratios identify members without an eligible protein measurement.",
    )
    b.tab(
        "CD reduced set",
        read("gutprotein/without_S100_triad"),
        "S100 correlations after excluding S100A8, S100A9 and S100A12. BH across these two sensitivity tests.",
    )
    p = read("protein/paired").drop(columns="q")
    bh(p, 138, "p", "q_all")
    h = read("protein/paired_contrasts")
    bh(h, 16, "p_boot", "q_boot")
    g = ["CXCL9", "CXCL10", "CXCL11", "S100A12", "CXCL8"]
    sel = p[p.feature.isin(g) & p.dx.eq("Both") & p.injury_adjusted]
    assert len(sel) == 10
    for target, v1 in sel.groupby("feature"):
        diff = (
            v1.loc[v1.test.eq("Same target"), "beta"].item()
            - v1.loc[~v1.test.eq("Same target"), "beta"].item()
        )
        assert_close(diff, h.loc[h.injury_adjusted & h.target.eq(target), "difference"].item())
    b.tab(
        "E coefficients",
        sel,
        "Standardized rank regression. HC3 t intervals and two-sided t tests. q_all uses all 138 tests. Same target denotes cognate RNA.",
    )
    b.tab(
        "F differences",
        h[h.injury_adjusted],
        "Cognate RNA minus program coefficient. The unweighted means cover the five targets or the indicated subset. 5,000 participant bootstrap resamples. BH over 16 tests.",
    )
    b.tab(
        "All regressions",
        p,
        "Full regression family. Both indicates pooled diagnoses. The tissue IFN row for IDO1 RNA has an RNA outcome.",
    )
    b.tab(
        "All bootstrap tests",
        h,
        "Two-sided bootstrap probabilities and percentile intervals with and without injury adjustment.",
    )
    b.done()


def sup():
    b = Book(
        "SupFig23",
        "Supplementary Fig. 23 | Lung protein changes in two fibrotic diseases",
        [
            stats,
            (
                "Samples",
                "Idiopathic pulmonary fibrosis (IPF), 5 cases. Fibrotic hypersensitivity pneumonitis (fHP), 10 cases. Both groups share 7 controls without interstitial lung disease from lung cancer resections. No direct comparison of IPF and fHP is shown.",
            ),
            (
                "Effects",
                "Case minus control mean of normalized log2 intensities. Nonpositive intensities were treated as missing. Sample medians were subtracted before taking median intensities within a gene. Welch intervals are shown throughout.",
            ),
            (
                "Source",
                "Supplementary Table 5 lists the proteomics study and its associated files.",
            ),
        ],
    )
    a = new("supp/plot_23A")
    z = new("supp/plot_23B")
    bh(a, 4)
    assert len(z) == 24 and set(z.gene) == set(
        a.loc[a.program.eq("S100"), "genes"].iloc[0].split("|")
    )
    b.tab(
        "A program scores",
        a,
        "Twelve proteins quantified in all 22 specimens per program. Exact permutations of 792 IPF and 19,448 fHP assignments. BH across four tests.",
    )
    b.tab(
        "B S100 members",
        z,
        "Estimates for each complete S100 program member in both diagnoses. row gives the plotting order. n1, cases. n0, controls.",
    )
    d = read("jointprotein/lung_all").drop(columns=["blood_q", "blood_sign"])
    for name, n in [("IPF", 6266), ("fHP", 6295)]:
        v = d[d.diagnosis.eq(name)]
        bh(v, n)
        assert_close(
            v.set_index("gene").loc[z[z.diagnosis.eq(name)].gene, ["effect", "p", "q"]],
            z[z.diagnosis.eq(name)][["effect", "p", "q"]],
        )
        b.tab(
            name + " tests",
            v,
            "Welch t tests across all eligible proteins. BH within this diagnosis.",
        )
    b.done()
    b = Book(
        "SupFig24",
        "Supplementary Fig. 24 | Recurrent changes in circulating proteins and metabolites",
        [
            stats,
            (
                "Tile colors",
                "A tile reports the sign of the effect multiplied by −log10 of its two-sided P value. Multiple assay values are summarized by their median. The workbook retains the values before color truncation to ±5. Blank tiles have no estimate.",
            ),
            (
                "Replication",
                "Upward and downward partial-conjunction tests evaluated recurrence across studies and disease families. The two-sided test uses twice the smaller directional probability, capped at one. pc_p gives this P value. Row q values use all tested targets within each assay class.",
            ),
            (
                "Contrasts",
                "n1 and n0 count cases and controls for an assay. Repeated measurements and shared controls preclude summing these counts. fdr refers to the original assay screen. The source links and case definitions are in Supplementary Table 5.",
            ),
        ],
    )
    for letter, label, k, base, total, n in [
        ("A", "proteins", "gene", "subjects", 1242, 8),
        ("B", "metabolites", "matched_label", "metabolites", 184, 14),
    ]:
        out = read("protein/" + base)
        bh(out, total)
        z = new("supp/plot_24" + letter).rename(columns={"gene": k})
        assert len(z) == n and set(z[k]) == set(out.loc[out.q < 0.05, k])
        assert_close(out.set_index(k).loc[z[k], ["q", "p"]], z[["q", "pc_p"]])
        b.tab(
            letter + " " + label,
            z,
            "Heatmap scores in display order and recurrence P and q values.",
        )
        b.tab(
            letter + " full screen",
            out,
            "All tested "
            + label
            + " with contributing study and disease family counts. BH across "
            + format(total, ",")
            + " tests.",
        )
        s = read("protein/" + label[:-1] + "_input")
        if k == "gene":
            s = s[s.unit.eq("subject") & s.tissue.ne("saliva")]
        assert s.study.nunique() == 5
        b.tab(
            letter + " assay effects",
            s,
            "Study-level assay estimates in the original scale, including targets ineligible for the recurrence test.",
        )
    b.done()
    b = Book(
        "SupFig25",
        "Supplementary Fig. 25 | Intestinal transcription and circulating metabolite groups",
        [
            stats,
            (
                "A and B",
                "Both programs entered the same model in 156 IBDome participants. Models adjusted for diagnosis, tissue injury, age, sex, center and ileal biopsy fraction. Coefficients use standardized ranks.",
            ),
            (
                "C",
                "Blood scores are means of standardized log2 assay signals. Positive coefficients indicate higher scores in cases. The COPD model includes sex and smoking. CD and UC share controls.",
            ),
            (
                "Interpretation",
                "Blood measurements are from five studies without participant linkage to IBDome. Groups were selected after inspection of individual metabolites. Supplementary Table 5 lists the study sources.",
            ),
        ],
    )
    for s, num, tit, msg in [
        (
            "tissue_associations",
            28,
            "A coefficients",
            "Joint regression coefficients for each tissue transcript.",
        ),
        ("direct_contrasts", 14, "B differences", "IFN minus S100 slope in each tissue model."),
        ("circulation", 27, "C blood estimates", "Study-level differences in circulating scores."),
    ]:
        x = read("metabolism/" + s)
        bh(x, num)
        b.tab(
            tit,
            x,
            msg + " Two-sided t tests with HC3 standard errors. BH across " + str(num) + " tests.",
        )
    v = read("metabolism/replication")
    bh(v, 6)
    b.tab(
        "C replication",
        v,
        "Directional partial conjunction across at least two study sources. BH over the six groups.",
    )
    b.tab(
        "Group membership",
        read("metabolism/groups"),
        "Metabolite labels and transcripts included in each biochemical group.",
    )
    b.done()


if __name__ == "__main__":
    import argparse

    tasks = {f.__name__: f for f in (reg, spatial, organ, fig8, sup)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tasks", nargs="+", choices=tasks)
    for name in parser.parse_args().tasks:
        tasks[name]()
