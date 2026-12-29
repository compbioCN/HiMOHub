from pathlib import Path
import os
import pandas as pd, openpyxl as ox, re
from openpyxl.utils import get_column_letter as C
from openpyxl.styles import Font, PatternFill, Alignment
from copy import copy

here = Path(__file__).resolve().parent
inputs = Path(os.environ.get("HIMO_STUDY_ROOT", here.parent))
validation = inputs / "HiMOHub_step55"
S = here / "release/Submission"
(S / "Source_Data").mkdir(exist_ok=True, parents=True)
O = inputs / "HiMOHub_step54/release/Submission"
t = {4: [], 7: [], 8: []}


def put(k, name, path, desc):
    t[k].append((name, path + ".tsv", desc))


def r(n, f, d):
    put(4, n, "reliability/" + f, d)


def v(n, f, d):
    put(4, n, "validation/public/" + f, d)


def s(n, f, d):
    put(7, n, "spatial/" + f, d)


def e(n, f, d):
    put(8, n, "external/public/" + f, d)


r(
    "E precision",
    "overall",
    "Global intensity minus bias. Figure uses t_low, t_high and exact_p. Bootstrap limits are low, high. Separate BH families for five bootstrap and four exact tests.",
)
r(
    "E pairs",
    "all_pairs",
    "54 pairs. Training agreement is mean within-lineage correlation between disjoint gene panels. The gap is intensity minus bias. Matched tests include 55 candidates in correction.",
)
r(
    "E sources",
    "test_sources",
    "13 held-out sources, each given equal weight. Scores and differences reflect available pairs.",
)
r(
    "E subset checks",
    "subsets",
    "Exact tests over six summaries. Counts of replicated pairs always refer to the original two-stage test. No matched pair count is inferred from them.",
)
r(
    "E random halves",
    "alternative_gene_splits",
    "Repeat zero is the archived partition. Remaining rows are alternative gene partitions. Eligible counts source by pair observations.",
)
v(
    "E additional",
    "replication",
    "First two rows are four further sources from the same reference with no matching discovery or screening identifiers. Other rows are sensitivity checks.",
)
v(
    "E additional sources",
    "source_means",
    "Use primary and canonical together for the T cell and myeloid comparison. Alternative combinations can share people.",
)
v(
    "E selection",
    "screen",
    "Donor, sampling and lineage eligibility among additional candidates. Trio membership depends on available cells and count depth.",
)
v(
    "E source identifiers",
    "registration_check",
    "Available identifier checks against 292 discovery and screening registrations. Absence of a match cannot exclude unreported participant reuse.",
)
v(
    "E provenance",
    "source_audit",
    "Assessment of projects and publication links. An excluded source was not eligible for the additional validation set.",
)
s(
    "GH compartments",
    "study_summary",
    "Log2 odds and back-transformed OR. Filled circles are CosMx (GSE314158, GSE283625, GSE234713). Open circles are Visium (GSE206391, GSE202011, GSE283945). Use the original G allocation sheet for adjusted tests of the S100 benchmark.",
)
s(
    "H program screen",
    "panel",
    "Skin minus UC log2 OR for CosMx. rep_delta is skin minus Crohn’s disease on Visium. both_p is the larger P for agreement in sign and 1 otherwise. both_q adjusts 67 tests.",
)
s(
    "H gene coverage",
    "programs",
    "Eleven recurrent programs. At least five common genes required. Six programs qualified. Overlapping programs explain the difference between 67 tests and 64 genes.",
)
s(
    "H spatial boundaries",
    "panel_strict",
    "Additional restrictions on the signs of the epithelial minus immune marker scores.",
)
s(
    "H transcript threshold",
    "panel_ten",
    "At least ten target transcripts required for each estimate.",
)
s("H separate skin", "separate_skin", "Results for the two skin studies separately.")
s(
    "H per-cell rates",
    "abundance",
    "Rates per profile or by transcript depth within study. For spots the unit is a region with multiple cells.",
)
s(
    "H rate comparisons",
    "abundance_comparison",
    "Skin minus intestine for log2 rate ratios. Each platform has eight follow-up comparisons.",
)
s(
    "H subsets",
    "IL32_subsets",
    "IL32 by lesion status and sample context. Different genes and cell definitions in the kidney series preclude direct comparison of magnitudes.",
)
s(
    "H comparator check",
    "IL32_comparator",
    "Omit one comparator at a time. Study columns are log2 OR, not P values.",
)
s(
    "H renal panel",
    "xenium_bridge",
    "Xenium and other studies restricted to reduced gene coverage. Interpret within series only.",
)
s(
    "GH sections",
    "visium_inventory",
    "Section inclusion and spot definitions. Additional organs are contextual comparisons. See Software 9 for thresholds and counts.",
)
s(
    "GH Crohn links",
    "cd_crosswalk",
    "CD biopsy links for G and H only. McGregor et al., doi 10.1038/s41586-025-09744-y, Supplementary Table 1 and GEO titles. The descriptive spatial analysis in A retains all 25 specimens.",
)
s(
    "I paired lineages",
    "atlas_studies",
    "Dots in I use delta_median. Epithelial minus T cell log2(1 + CPM) within donor, median per study source. Each source has one vote.",
)
s(
    "I lineage tests",
    "atlas_tests",
    "Delta is skin minus gut in mean source medians. Exact two-sided permutation across sources. BH across 18 genes and two outcomes, separately for all and case-only analyses.",
)
put(
    8,
    "AB site ranking",
    "regional/regional",
    "Fraction of discordant histological pairs ranked correctly. Ties count one half. Equal weight per person. Null is 0.5 or zero for score differences. BH across 132 tests.",
)
e(
    "G external studies",
    "overlap",
    "New series checked against the original studies, including all available public identifiers. Links to study records. Publication identifiers supplied by GEO.",
)
e(
    "G effects",
    "coefficients",
    "Standardized slopes for two simultaneous scores. Panel G displays IFN response versus Early response. Paired scalp and disease extent analyses share participants. BH families of 32 and 48 coefficients.",
)
e(
    "G magnitude",
    "dominance",
    "Test of intensity greater than absolute bias. p and q are directional. p_two and q_two use the stricter two-sided criterion reported in the article. Primary and secondary families include 16 and 24 tests.",
)
e(
    "G signed difference",
    "signed_exploratory",
    "Exploratory slope of intensity minus signed bias. Signs are reversed in the text when reporting bias minus intensity.",
)
e(
    "G panel coverage",
    "coverage",
    "Fixed programs with at least four genes and two thirds of each panel. Gene lists follow the archived score order.",
)
e(
    "G patch grades",
    "skin_grades",
    "Challenge classes and skin reaction grades. Reference sites are retained in the primary paired analysis.",
)
e("G scalp batches", "scalp_batches", "Batch by disease state for the paired comparison.")
e(
    "G scalp extent",
    "scalp_extent",
    "Batch by clinical extent in 60 lesional samples. AAP includes patchy disease and AAP.T denotes transient cases. AT and AU were grouped as extensive disease.",
)
e(
    "G adjusted scalp",
    "scalp_sensitivity",
    "Exploratory adjustment for age, sex, center and array batch.",
)
e(
    "G adjusted difference",
    "scalp_sensitivity_signed",
    "Signed slope differences with additional covariates. Correction is separate from primary comparisons.",
)
e(
    "Other renal data",
    "descriptive",
    "Repeated samples without unique participant links. No participant-level test.",
)
e("G public files", "sources", "Download URLs and SHA-256 checksums used in external validation.")
w = ox.Workbook()
g = w.active
g.title = "Contents"
g.append(["Figure", "Worksheet", "Rows", "Interpretation"])


def style(q, color):
    q.freeze_panes = "B2"
    q.sheet_view.showGridLines = True
    q.auto_filter.ref = q.dimensions
    q.sheet_properties.tabColor = color
    q.row_dimensions[1].height = 30
    for i in range(1, q.max_column + 1):
        q.column_dimensions[C(i)].width = min(
            50,
            max(
                14,
                max(len(str(q.cell(j, i).value or "")) for j in range(1, min(35, q.max_row) + 1))
                + 3,
            ),
        )
        a = q.cell(1, i)
        a.font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
        a.fill = PatternFill("solid", fgColor=color)
        a.alignment = Alignment(vertical="center", wrap_text=True)


def append(q, row):
    q.append(row)
    for c in q[q.max_row]:
        if isinstance(c.value, str) and c.value.startswith("https://"):
            c.hyperlink = c.value
            c.style = "Hyperlink"
        if isinstance(c.value, str) and c.value.startswith("="):
            c.data_type = "s"
        if isinstance(c.value, float) and c.value != 0 and abs(c.value) < 0.0001:
            c.number_format = "0.000E+00"


def panel(wb, k, m, n, desc):
    z = wb.worksheets[0]
    z.append([str(k), m, n, desc] if k == 7 else [m, desc, n])
    ix = z.max_row
    z.row_dimensions[ix].height = 53
    for c in z[ix]:
        c.alignment = Alignment(vertical="center", wrap_text=True)
        if c.value == m:
            c.hyperlink = ox.worksheet.hyperlink.Hyperlink(
                ref=c.coordinate, location="'" + m + "'!A1"
            )
            c.style = "Hyperlink"
    if z.auto_filter.ref:
        z.auto_filter.ref = z.dimensions


for k, rows in t.items():
    fn = f"Source_Data/Fig{k}.xlsx"
    h = ox.load_workbook(O / fn)
    if k == 4:
        for z in list(h):
            if z.title.startswith("E "):
                old = z.title
                z.title = old[2:].capitalize()
                for rr in h.worksheets[0].rows:
                    if rr[0].value == old:
                        rr[0].value = z.title
                        rr[1].value = rr[1].value.replace("Panel E displays the bias rows. ", "")
    for m, path, desc in rows:
        dat = pd.read_table(
            validation / path, keep_default_na=False, na_values=["", "NA", "NaN"], low_memory=False
        )
        for bk in [w, h]:
            q = bk.create_sheet(m)
            q.append(list(dat.columns))
            for row in (
                dat.astype(object).where(dat.notna(), None).itertuples(index=False, name=None)
            ):
                append(q, list(row))
            style(q, {4: "234C76", 7: "08786F", 8: "654C8B"}[k])
        g.append([k, m, len(dat), desc])
        panel(h, k, m, len(dat), desc)
    if k == 7:
        h.worksheets[0]["D1"] = (
            "Figure 7 | Spatial organization and cellular distribution of S100 and cytotoxicity transcripts"
        )
        for i in range(h.worksheets[0].max_row - len(rows) + 1, h.worksheets[0].max_row + 1):
            h.worksheets[0].cell(i, 1).value = h.worksheets[0].cell(i, 2).value.split()[0]
    h.save(S / fn)
    print(fn, len(h.worksheets), flush=True)
style(g, "173F62")
for x, wd in zip("ABCD", [12, 31, 11, 99]):
    g.column_dimensions[x].width = wd
for row in g.iter_rows(min_row=2):
    q = row[1]
    q.hyperlink = ox.worksheet.hyperlink.Hyperlink(
        ref=q.coordinate, location="'" + q.value + "'!A1"
    )
    q.style = "Hyperlink"
    g.row_dimensions[q.row].height = 49
    for c in row:
        c.alignment = Alignment(vertical="center", wrap_text=True)
w.save(S / "Supplementary_Table_9.xlsx")
