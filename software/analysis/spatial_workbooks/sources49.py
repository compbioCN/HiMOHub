"""Rebuild display tables for Fig. 3, Fig. 7 and Supplementary Fig. 34.
The spatial field sheets are added separately by the plate assembly script.
"""

from pathlib import Path
import numpy as np, pandas as pd, openpyxl as xl
import math, textwrap, os
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.hyperlink import Hyperlink
from scipy.stats import false_discovery_control, ttest_1samp
from itertools import product

root = Path(__file__).resolve().parent
base = Path(os.environ.get("HIMO_STUDY_ROOT", root.parent)) / "donor_contrasts"
out = root / "release/Submission/Source_Data"
out.mkdir(parents=True, exist_ok=True)


def previous(fig):
    src = xl.load_workbook(base / f"release/Submission/Source_Data/{fig}.xlsx", read_only=True)
    tabs = {}
    for ws in src:
        it = ws.values
        head = next(it)
        tabs[ws.title] = pd.DataFrame(it, columns=head)
    src.close()
    return tabs


def read(rel):
    return pd.read_table(base / (rel + ".tsv"))


def bh(d):
    x = d[d.p.notna()].copy()
    assert np.allclose(false_discovery_control(x.p), x.q, atol=1e-17, rtol=1e-6)


def same(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-6, atol=1e-8)


def filt(d, k, v):
    return d[d[k] == v]


class Source:
    def __init__(self, stem, name):
        self.stem = stem
        self.name = name
        self.tables = {}
        self.items = []
        self.methods = []

    def add(self, pan, tab, df, desc):
        assert tab not in self.tables and len(tab) <= 31
        self.items.append([pan, tab, len(df), desc])
        self.tables[tab] = df

    def audit(self, pan, outcome, unit, method, pinfo, definition):
        self.methods.append([pan, outcome, unit, method, pinfo, definition])

    def field(self, panel, tab, text):
        self.items.append([panel, tab, None, text])

    def save(self):
        w = xl.Workbook()
        w.remove(w.active)
        w.properties.title = self.name
        w.properties.creator = "HiMOHub"
        idx = pd.DataFrame(
            [
                [
                    "All",
                    "Panel audit",
                    len(self.methods),
                    "Study units, comparisons and statistical methods",
                ]
            ]
            + self.items,
            columns=["Panel", "Worksheet", "Rows", self.name],
        )
        audit = pd.DataFrame(
            self.methods,
            columns=[
                "Panel",
                "Measurement",
                "Analysis units",
                "Method",
                "Statistical tests",
                "Interpretation",
            ],
        )
        data = {"Index": idx, "Panel audit": audit, **self.tables}
        top = "153959"
        dark = Font(name="Arial", bold=True, size=11, color="FFFFFF")
        body = Font(name="Arial", size=10, color="000000")
        link = Font(name="Arial", size=10, color="17577F", underline="single")
        for tab, df in data.items():
            ws = w.create_sheet(title=tab)
            ws.freeze_panes = "B2"
            ws.sheet_view.showGridLines = False
            ws.sheet_view.zoomScale = 90
            key = tab.split()[0]
            tint = (
                top
                if tab == "Index"
                else "13665D"
                if tab == "Panel audit"
                else ("295A81" if key[0] in "ABCD" else "285A5C")
            )
            ws.sheet_properties.tabColor = tint
            headerfill = PatternFill("solid", fgColor=tint)
            stripe = PatternFill("solid", fgColor="EDF5F9")
            align = Alignment(vertical="center")
            wrap = Alignment(vertical="center", wrap_text=True)
            widths = []
            for i, c in enumerate(df.columns, 1):
                if tab == "Index":
                    width = (11, 32, 11, 89)[i - 1]
                elif tab == "Panel audit":
                    width = (11, 26, 32, 48, 40, 46)[i - 1]
                elif len(df) and (
                    df[c].dtype == "object" or pd.api.types.is_string_dtype(df[c].dtype)
                ):
                    width = min(
                        max(15, len(str(c)) + 4, max(df[c].astype(str).str.len()) + 3),
                        82 if c in ("symbols", "genes", "genes_a", "genes_b") else 55,
                    )
                else:
                    width = min(34, max(15, len(str(c)) + 4))
                ws.column_dimensions[get_column_letter(i)].width = width
                widths.append(width)
            for r, vs in enumerate([list(df.columns), *df.itertuples(index=False, name=None)], 1):
                nlines = 1
                for j, v in enumerate(vs, 1):
                    if pd.isna(v):
                        v = None
                    if isinstance(v, np.generic):
                        v = v.item()
                    cell = ws.cell(r, j, v)
                    if cell.data_type == "f":
                        cell.data_type = "s"
                    cell.font = dark if r == 1 else body
                    cell.alignment = align
                    if r == 1:
                        cell.fill = headerfill
                    elif r % 2:
                        cell.fill = stripe
                    if isinstance(v, str):
                        lim = max(7, int(widths[j - 1] * (0.82 if r == 1 else 0.91)))
                        if len(v) > lim or tab in ("Index", "Panel audit"):
                            nlines = max(nlines, len(textwrap.wrap(v, width=lim)))
                            cell.alignment = wrap
                    if r > 1 and tab == "Index" and j == 2:
                        cell.hyperlink = Hyperlink(
                            ref=cell.coordinate, location="'" + v + "'!A1", display=v
                        )
                        cell.font = link
                    if isinstance(v, float) and math.isfinite(v):
                        cell.number_format = "0.0000E+00" if 0 < abs(v) < 0.001 else "0.000000"
                ws.row_dimensions[r].height = max(30 if r == 1 else 19, 16 * nlines + 5)
            ws.auto_filter.ref = ws.dimensions
        path = out / (self.stem + ".xlsx")
        tmp = out / ("." + self.stem + ".xlsx")
        w.save(tmp)
        w.close()
        check = xl.load_workbook(tmp, read_only=True)
        assert check.sheetnames == list(data)
        for tab, d in data.items():
            s = check[tab]
            assert s.max_row == len(d) + 1 and s.max_column == len(d.columns)
            assert tuple(d.columns) == next(s.values)
        check.close()
        os.replace(tmp, path)
        print(
            path.name, len(data), "sheets", sum(len(x) for x in data.values()), "rows", flush=True
        )


f3 = previous("Fig3")
f7 = previous("Fig7")
d = Source(
    "Fig3", "Figure 3 | Cellular distribution of the interferon and S100 responses across diseases"
)
s = Source(
    "Fig7",
    "Figure 7 | Spatial clustering of inflammatory programs and cellular localization of S100 transcripts",
)
u = Source(
    "SupFig34",
    "Supplementary Fig. 34 | Gene panels, promoter methylation and spatial distribution of inflammatory responses",
)
for pan in ["A", "B"]:
    m = f3["Panel audit"].set_index("panel").loc[pan]
    d.audit(pan, m.scope, m.n, m.test, m.p_or_q, m.note)
d.audit(
    "C",
    "Relative myeloid weight",
    "54 contrasts in 44 projects. The 42 sources include eight with additional clinical linkages.",
    "M/(M + T), where M denotes monocytes and macrophages and T denotes T cells. Average over donors within each arm and give both arms equal weight.",
    "Test average_gap, the mean weight difference for S100 minus IFN across sources. See CDE matched_effects.",
    "Weights describe relative expression in these two populations. Cell fractions and transcript contributions are distinct measures.",
)
d.audit(
    "D",
    "Difference in weights by study arm",
    "The same 42 sources, with at least three matched donors per arm.",
    "For each arm take S100 weight minus IFN weight. Subtract the study control gap from the case gap.",
    "The gap endpoint tests the mean case–control difference. No equivalence test was performed.",
    "Multiply weight differences by 100 to express them in percentage points. Study controls may have other diagnoses.",
)
d.audit(
    "E",
    "Case minus control expression",
    "Donors with positive denominators for both programs in the same tissue and condition. The n1 and n2 columns count eligible cases and controls.",
    "For each lineage take mean log₂(1 + counts per million) across measured panel genes. Intensity averages the two lineage scores. At least 80% gene coverage is required.",
    "The suffixes _M and _T refer to changes in the individual lineages. The suffix _intensity denotes the change in the two-lineage mean.",
    "Expression changes are in score units. The _allocation endpoints refer to changes in relative myeloid weight.",
)
d.audit(
    "C–E",
    "Statistical design",
    "Average contrasts within project and projects within source. Give sources equal weight. Source codes R01–R42 match Supplementary Table 7.",
    "Two-sided one-sample t tests across source estimates with 95% t intervals. The p_sign column reports an exact two-sided sign test.",
    "Benjamini–Hochberg (BH) adjustment of primary P values across ten outcomes in three subsets, 30 tests in total.",
    "The added sources extend the analysis of the existing atlas. The restricted subset excludes sources used for program discovery or prior pooled analyses.",
)
for old, new in [("C", "F"), ("D", "G")]:
    m = f3["Panel audit"].set_index("panel").loc[old]
    d.audit(
        new,
        m.scope,
        m.n,
        m.test,
        m.p_or_q.replace("C site", "F site")
        .replace("C bulk", "F bulk")
        .replace("D full", "G full"),
        m.note,
    )
for name in ["A cell models", "A cell recurrence", "B donor contrasts", "AB panel genes"]:
    d.add(name.split()[0], name, f3[name], f3["Index"].set_index("Worksheet").loc[name].iloc[-1])
ct = read("donor/matched_contrasts")
sw = read("donor/source_weights")
ef = read("donor/matched_effects")
genes = read("donor/signatures")
genes = genes[genes.program.isin(["IFN disjoint", "S100 disjoint"])]
assert list(genes.symbols.str.split("|", regex=False).str.len()) == [29, 28]
assert not set.intersection(*map(lambda x: set(x.split("|")), genes.symbols))
assert len(ct) == 54 and ct.project.nunique() == 44 and ct.source_id.nunique() == 42
sw["added"] = sw.source_id.isin(sw[sw.subset == "Added"].source_id).astype(int)
alias = {key: f"R{i:02d}" for i, key in enumerate(sorted(set(ct.source_id)), 1)}
for frame in [sw, ct]:
    frame["table_code"] = frame.source_id.map(alias)
    assert frame.table_code.notna().all()
arms = read("donor/weight_arms")
arms = arms[arms.contrast.isin(ct.contrast)][
    ["contrast", "group", "n", "IFN", "S100", "gap", "project", "source_id"]
].copy()
assert len(arms) == 108 and arms.n.min() >= 3
for grp, ep in [(0, "gap_ref"), (1, "gap_case")]:
    avg = (
        arms[arms.group == grp]
        .groupby(["source_id", "project"])
        .gap.mean()
        .groupby("source_id")
        .mean()
    )
    same(avg, sw[sw.subset == "All"].set_index("source_id").loc[avg.index, ep])
for sub, frame in zip(
    ef["subset"].unique(),
    [ct, ct[ct.added == 1], ct[(ct.added == 1) & ~ct.discov_prior & ~ct.pooled_prior]],
):
    for row in ef[ef.subset == sub].itertuples():
        avg = (
            frame.groupby(["source_id", "project"])[row.endpoint].mean().groupby("source_id").mean()
        )
        assert len(avg) == row.sources
        same(row.mean, avg.mean())
        assert np.isclose(ttest_1samp(avg, 0).pvalue, row.p, atol=1e-30, rtol=1e-5)
bh(ef)
ef["subset"] = ef["subset"].replace(
    {"Additional donor comparisons outside the discovery and tissue analyses": "Added outside all four rosters"}
)
sw["subset"] = sw["subset"].replace({"Added unused": "Added outside primary rosters"})
ct = ct[
    [
        "contrast",
        "project",
        "source_id",
        "table_code",
        "added",
        "case",
        "reference",
        "tissue",
        "modality",
        "n1",
        "n2",
    ]
    + list(ef.endpoint.unique())
    + ["discov_prior", "pooled_prior"]
]
d.add(
    "C–D",
    "CDE source_weights",
    sw,
    "Select All for the 42 sources. The added flag highlights the eight sources with new comparisons.",
)
d.add(
    "C–E",
    "CDE matched_effects",
    ef,
    "Source means, 95% confidence intervals and BH q values. Use the All subset for primary estimates.",
)
d.add(
    "C–E",
    "CDE matched_contrasts",
    ct,
    "Case minus control at each site. The average_gap column averages the S100 minus IFN gap across arms.",
)
d.add(
    "C–D",
    "CD weight arms",
    arms,
    "Weights by contrast. Group 1 denotes cases and 0 denotes controls. The n column counts eligible donors.",
)
d.add(
    "C–E",
    "CDE signatures",
    genes,
    "Nonoverlapping panels after removing ANKRD22 from both lists and UTY from S100.",
)
for title, desc in [
    ("bulk median", "Median source effects in 25 settings."),
    ("bulk models", "Case–reference effects from bulk assays."),
    ("site tests", "Site-specific recurrence across sources."),
    ("bulk recurrence", "Global recurrence for 77 programs."),
]:
    d.add("F", "F " + title, f3["C " + title], desc)
d.add(
    "F–G", "FG full genes", f3["CDE full genes"], "Full gene panels for the 11 recurrent responses."
)
d.add(
    "G",
    "G full contrasts",
    f3["D full contrasts"],
    "Standardized IFN effect minus S100 effect in each setting.",
)
for name in ["all source effects", "tests"]:
    d.add(
        "G",
        "G " + name,
        filt(f3["DE " + name], "kind", "Full"),
        "Full panels. Supplementary Fig. 34A also reports the restricted gene sets.",
    )
d.save()
# Distinct measurements, spatial spots (A–D) and CosMx (E–G).
s.audit(
    "A",
    "Spatial clustering within sections",
    "Five primary tissues with 77 sections and 57 donors or specimens. Two intestinal series provide additional evidence.",
    "Δr subtracts more distant spot correlations from neighboring spot correlations. Average sections within a donor or specimen.",
    "Directional partial conjunction across at least two primary tissue groups. BH over 15 programs.",
    "The 105 between-program comparisons constitute a separate family. Spots can include several cell populations.",
)
s.audit(
    "B",
    "Complement and matrix program near fibroblast markers",
    "Each donor or specimen contributes once per tissue. Sample sizes are in n.",
    "Test the average Δr. Intervals use the t distribution with n − 1 degrees of freedom.",
    "Two-sided one-sample t tests. The P values in the plot are unadjusted. See Recurrence for partial conjunction tests.",
    "Intestine denotes Crohn’s disease and duodenum denotes celiac disease.",
)
s.audit(
    "C",
    "Matrix versus complement components",
    "Donors or specimens in each tissue.",
    "Subtract the complement Δr from the matrix Δr for neighboring fibroblast markers.",
    "Two-sided one-sample t tests. BH across 75 primary and 30 intestinal component tests separately.",
    "See Component definitions for the gene sets and Supplementary Fig. 34D–F for the spot maps.",
)
s.audit(
    "D",
    "Lesional minus nonlesional Δr",
    "21 participants in two studies, GSE202011 and GSE206391.",
    "Subtract the two site averages for each participant before testing the difference.",
    "Two-sided one-sample t tests and 95% t intervals on the paired differences. BH across 105 program pairs.",
    "A positive value indicates higher local association in lesional skin. See D all pairs for the full family.",
)
s.audit(
    "E–F",
    "Spatial RNA grouped by protein staining",
    "Illustrative fields from psoriasis skin and ulcerative colitis (UC) colectomy tissue.",
    "Match fluorescence and RNA in the same segmented cells. Spatial coordinates are local to each field.",
    "Descriptive maps. Statistical tests use all eligible fields and the donor or specimen as the replicate.",
    "Pan-cytokeratin (PanCK) and CD45 define the compartments. S100A8 and S100A9 measurements are RNA counts.",
)
g_def = "Within each field compare cells above the PanCK median and below the CD45 median to cells with the reverse pattern. Exclude ties. An odds ratio (OR) above 1 favors the PanCK-high compartment."
g_test = "Two-sided exact sign flips on unit log₂ ORs. BH over all nine tests across three targets and three studies. Back-transform means and 95% t intervals."
g_units = "Seven participants with paired skin sites, eight with UC colectomy tissue and nine mixed colon specimens without verified person identifiers."
g_note = "Use the same nine comparator genes for the pair and each single gene. Average paired skin log₂ ORs within person before testing. The linkage table counts all cells before gating."
s.audit(
    "G",
    "S100A8 and S100A9 relative to nine other program transcripts",
    g_units,
    g_def,
    g_test,
    g_note,
)
s.audit(
    "G",
    "Mantel–Haenszel (MH) terms",
    "Stratify the raw transcript counts by field within each specimen.",
    "Let a and b denote target and comparator counts in the PanCK-high gate, and c and d those counts in the CD45-high gate. For each informative field, n = a + b + c + d.",
    "For the specimen, num = Σ(ad/n), den = Σ(bc/n) and OR = num/den.",
    "LS and NL indicate lesional and nonlesional skin. Record numbers are local to a study. Unit codes correspond to Supplementary Table 7.",
)
desc = f7["Guide"].set_index("Worksheet or note").Contents.to_dict()
for key in [
    "A local clustering",
    "B fibroblast markers",
    "C component contrast",
    "G paired skin",
    "G all pairs",
    "G study results",
]:
    title = "D" + key[1:] if key.startswith("G ") else key
    s.add(title[0], title, f7[key], desc[key])
s.field("E", "E skin field", "Illustrative field from psoriatic skin, GSE314158.")
s.field(
    "F", "F UC field", "Illustrative field from ulcerative colitis colectomy tissue, GSE283625."
)
alloc = read("spatial/allocation")
sp = read("spatial/allocation_specimens")
sp["unit_code"] = sp.record.map(lambda x: f"U{x:02d}")
sp.loc[sp.project == "GSE283625", "group_code"] = "UC"
ls = read("spatial/paired_site")
ln = read("spatial/linkage")
markers = read("spatial/genes")
markers = markers[markers.program.str.startswith("S100")].copy()
markers["role"] = np.where(markers.gene.isin(["S100A8", "S100A9"]), "Target", "Comparator")
markers = markers.drop(columns="weight")
assert (
    len(markers) == 11
    and len(sp) == 93
    and len(alloc) == 9
    and ln.used.sum() == 847698
    and ln.n_fields.sum() == 541
)
same(np.log2(sp.num / sp.den), sp.log2odds)


def signed(x):
    x = np.array(x)
    return (
        np.abs(np.array(list(product([-1, 1], repeat=len(x)))) @ x) >= abs(x.sum()) - 1e-10
    ).mean()


for r in alloc.itertuples():
    z = sp[(sp.project == r.project) & (sp.test == r.test)].groupby("record").log2odds.mean()
    assert len(z) == r.n
    same(z.mean(), r.effect)
    same(2 ** z.mean(), r.odds_ratio)
    same(signed(z), r.p)
    ci = ttest_1samp(z, 0).confidence_interval()
    same([ci.low, ci.high], [r.lo, r.hi])
for r in ls.itertuples():
    z = sp[(sp.project == "GSE314158") & (sp.test == r.test)].pivot(
        index="record", columns="group_code", values="log2odds"
    )
    same(2 ** (z.LS - z.NL).mean(), r.ratio)
    same(signed(z.LS - z.NL), r.p)
bh(alloc)
bh(ls)
s.add(
    "G",
    "G allocation",
    alloc[alloc.test == "pair"],
    "ORs for S100A8 and S100A9 combined. Supplementary Fig. 34G includes all nine allocation tests.",
)
s.add(
    "G",
    "G allocation_specimens",
    sp[sp.test == "pair"],
    "Field-stratified transcript ORs. The num and den columns are the two MH terms.",
)
s.add(
    "E–G",
    "EFG linkage",
    ln,
    "Cell, field, specimen and analysis-unit counts before dividing cells into compartments.",
)
s.add(
    "E–G",
    "EFG genes",
    markers,
    "Common S100 panel across the three CosMx studies. Transcript counts are unweighted.",
)
for key, pan in [
    ("Recurrence", "A–B"),
    ("Program estimates", "A–B"),
    ("Components", "C"),
    ("Heterogeneity", "A–C"),
    ("Component comparisons", "C"),
    ("Pair definitions", "A, D"),
    ("Marker definitions", "B–C"),
    ("Component definitions", "C"),
    ("Study scope", "A–D"),
]:
    s.add(pan, key, f7[key], desc[key])
s.save()

# Supplemental analyses.
m = f3["Panel audit"].set_index("panel").loc["E"]
u.audit(
    "A",
    "Gene panels in bulk tissue",
    m.n,
    "Two-sided one-sample t tests on standardized IFN minus S100 case effects within source. BH across 25 full and 24 restricted comparisons separately.",
    m.p_or_q,
    "Full estimates also appear in Fig. 3G. Unique denotes the exclusive panel with 19 IFN genes and 11 S100 genes. The latter excludes S100A8 and S100A9.",
)
u.audit(
    "B",
    "Case minus reference difference in relative IFN versus S100 promoter methylation",
    "Two CD19-positive B-cell series in systemic lupus erythematosus (SLE) and two mucosal series in UC. The two UC series appeared in one paper.",
    "Average TSS200 and TSS1500 probes within gene, subtract background matched on coverage and CpG island fraction, then average across genes. Remove ANKRD22 from both panels.",
    "Two-sided t tests from linear models with the listed adjustments and pair terms where applicable. BH across 93 eligible contrasts in Supplementary Table 7.",
    "Effects in β units. The four highlighted comparisons require at least 15 genes per panel. Subjects are not linked across assays.",
)
u.audit(
    "C",
    "RNA scores in promoter-matched gene sets",
    "Two B-cell and four colon contrasts. The epithelial analysis reuses donors from GSE231993.",
    "In each donor, subtract the S100 mean from the IFN mean across covered genes in log₂(1 + counts per million). Retain measured zeros.",
    "Two-sided Welch tests with 95% intervals. BH across all six tests. The HC3 sensitivities use a separate BH correction. Exact permutation P values are unadjusted.",
    "The two assays come from different data sets. The results compare directions at the study level.",
)
u.audit(
    "D–F",
    "Transcript scores across nearby spots",
    "GSM8674659, the largest Crohn’s disease section in GSE283945, 4,961 spots.",
    "D, fibroblast marker score in neighboring spots. E and F, residual matrix and complement scores.",
    "Descriptive maps. See Fig. 7B,C for tests across participants or specimens.",
    "The y axis is inverted. Color values saturate at ±2 s.d. A spot may contain multiple cell types.",
)
u.audit("G", "S100A8 and S100A9 separately", g_units, g_def, g_test, g_note)
u.audit(
    "H",
    "Lesional versus nonlesional skin",
    "Seven participants in GSE314158, each with two skin sites.",
    "For each participant subtract the nonlesional log₂ OR from the lesional log₂ OR for the transcript pair.",
    "Two-sided exact sign flips on differences, with BH across the pair and both individual genes. Exponentiation gives the geometric ratio and 95% t interval.",
    "Select pair in H paired_site and GSE314158 with pair in GH allocation_specimens. LS denotes lesional skin and NL denotes nonlesional skin. See Fig. 7G for the pooled analysis.",
)
for old, name, text in [
    (
        "E plotted effects",
        "A plotted effects",
        "Within-source standardized effects in the four plotted settings.",
    ),
    (
        "DE tests",
        "A tests",
        "Two test families for full and restricted gene panels in all settings.",
    ),
    ("DE all source effects", "A all source effects", "All input effects for the source means."),
    (
        "E exclusive genes",
        "A exclusive genes",
        "Restricted panels exclude genes overlapping other programs.",
    ),
    ("CDE full genes", "A full genes", "Full IFN and S100 panels."),
]:
    frame = f3[old]
    if old.startswith("CDE"):
        frame = frame[frame.family.isin(f3["E exclusive genes"].family)]
    u.add("A", name, frame, text)
for k, t in f3["DE tests"].groupby("kind"):
    bh(t)
meth = read("methyl/final_ifn_vs_s100")
assert meth.p.notna().sum() == 93
bh(meth)
order = [
    "GSE59250_GPL13534_CD19",
    "GSE110607_GPL13534_CD19",
    "GSE32146_GPL13534_UC",
    "GSE42921_GPL13534_UC",
]
focus = meth.set_index("contrast", drop=False).loc[order]
assert len(focus) == 4
rcheck = read("donor/crosscheck")
bh(rcheck)
u.add(
    "B",
    "B methylation",
    focus,
    "Four focus contrasts. Effect is the adjusted IFN change minus the adjusted S100 change.",
)
u.add(
    "C",
    "C crosscheck",
    rcheck.drop(columns=["key", "id"]),
    "RNA change in IFN minus S100. The primary effect is delta. CXG 1, 2 and 3 follow CELLxGENE file order.",
)
u.add(
    "C",
    "C genes",
    read("donor/crosscheck_genes"),
    "Genes in the RNA contrasts for each corresponding promoter panel.",
)
u.add("D–F", "DEF spot values", f7["DEF spot values"], desc["DEF spot values"])
u.add(
    "D",
    "D markers",
    f7["Marker definitions"],
    "Cell marker genes for spot analyses. Panel D uses fibroblast markers.",
)
u.add(
    "E–F",
    "EF components",
    f7["Component definitions"],
    "The Matrix and C1Q rows define the two plotted components.",
)
u.add(
    "G",
    "G allocation",
    alloc[alloc.test != "pair"],
    "Single-gene transcript ORs. The effect, lo and hi columns use the log₂ scale.",
)
u.add(
    "G",
    "G combined tests",
    alloc[alloc.test == "pair"],
    "Combined-gene tests from Fig. 7G complete the family of nine tests for BH adjustment.",
)
u.add(
    "G–H",
    "GH allocation_specimens",
    sp,
    "For each specimen, the MH odds ratio equals num/den. Record numbers are local to the project.",
)
u.add(
    "G–H",
    "GH genes",
    markers,
    "Common transcript panel. Each target uses the same nine comparator genes.",
)
u.add(
    "H",
    "H paired_site",
    ls,
    "Lesional to nonlesional ratio of ORs for the pair and each constituent gene.",
)
u.save()
