"""Publication workbooks for the newly integrated panels. See Source_workbooks.md for the full input tree."""

from old import *
import pandas as pd, numpy as np
from openpyxl import Workbook, load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter as letter
from openpyxl.worksheet.hyperlink import Hyperlink
from openpyxl.formatting.rule import CellIsRule
from functools import lru_cache

cpath = N / "core/public"
opath = N / "origin"
spath = N / "spatial"
bpath = N / "blood/public"
dx = dict(
    zip(
        "01.01 01.02 01.03 01.04 01.05 01.06 01.07 01.08 01.11 01.12 02.01 02.02 02.04 02.05 02.06 02.07 02.09 03.01 03.02 03.05 04.01 04.05 05.01 06.01 06.02 06.03 06.06 07.01 07.02 07.04 07.05 08.01 08.03 08.04 08.05 08.09 09.01".split(),
        "Rheumatoid arthritis|Systemic lupus erythematosus|Axial spondyloarthritis|Sjögren disease|Systemic sclerosis|Polymyositis|Dermatomyositis|Behçet disease|Still disease|ANCA-associated vasculitis|Crohn disease|Ulcerative colitis|Autoimmune hepatitis|Primary biliary cholangitis|Metabolic dysfunction-associated steatohepatitis|Acute pancreatitis|Celiac disease|Asthma|Chronic obstructive pulmonary disease|Rhinitis|Multiple sclerosis|Guillain–Barré syndrome|Atherosclerosis|Psoriasis|Atopic dermatitis|Vitiligo|Hidradenitis suppurativa|IgA nephropathy|Lupus nephritis|Interstitial cystitis or bladder pain syndrome|Endometriosis|Periodontitis|Peri-implantitis|Oral lichen planus|Recurrent aphthous stomatitis|Pulpitis|Sepsis".split(
            "|"
        ),
        strict=True,
    )
)


@lru_cache(None)
def load(root, n):
    source = root / (n + ".tsv")
    if root == cpath and not source.exists():
        archived = D / "aggregate" / (n + ".tsv.gz")
        if archived.exists():
            source = archived
    x = pd.read_table(
        source,
        dtype={i: str for i in ["dx", "dxA", "dxB", "diagnoses", "case_codes", "id"]},
        low_memory=False,
    )
    for post in ["", "A", "B"]:
        key = "dx" + post
        if key in x and "disease" + post in x:
            assert set(x[key]) <= set(dx)
            x["disease" + post] = x[key].map(dx)
    if "diagnoses" in x:
        x = x.rename(columns={"diagnoses": "diagnosis_codes"})
    if "source" in x and "block" in x and n in ["overall_per_source", "contrast_sources"]:
        x = x.drop(columns="source")
    return x


def core(n):
    return load(cpath, n).copy()


def ori(n):
    return load(opath, n).copy()


def sp(n):
    return load(spath, n).copy()


def bl(n):
    return load(bpath, n).copy()


def bind(x, y):
    return pd.concat([x, y], ignore_index=True)


def condition(b):
    return (b.left == "MonoMac") & (b.right == "DC") & (b.program == "IL1R2 response")


def part(y):
    x = ori(y)
    return x[condition(x)].reset_index(drop=True)


def workbook_legend(k):
    if k == "Table6":
        return "Supplementary Table 6"
    return label(I[k])


def file_for(k):
    if k == "Table6":
        return S / "Supplementary_Table_6.xlsx"
    return src / (I[k] + ".xlsx")


def formatted(sh, s, cls):
    c = WriteOnlyCell(sh, value=s)
    c.font = Font(
        name="Arial",
        size=10,
        bold=cls in ["head", "key"],
        color="FFFFFF" if cls == "head" else "124875" if cls in ["key", "url"] else "101820",
        underline="single" if cls == "url" else None,
    )
    c.alignment = Alignment(wrap_text=cls != "url", vertical="center")
    if cls in ["head", "key"]:
        c.fill = PatternFill("solid", fgColor="193D5D" if cls == "head" else "E7F2F4")
    return c


class Book:
    def __init__(self, k, title, info=()):
        self.title = title
        self.k = k
        self.name = workbook_legend(k)
        self.data = []
        self.info = [
            ("Content", self.name + " | " + title),
            *info,
            (
                "Reading the tables",
                "An empty field denotes missing coverage, an ineligible test or an inapplicable value. q denotes a Benjamini–Hochberg adjusted P value within the indicated test family. Confidence intervals are pointwise 95% intervals unless specified otherwise.",
            ),
        ]

    def add(self, n, x, s):
        assert (
            len(x) > 0
            and n not in [v[0] for v in self.data]
            and len(n) <= 31
            and x.columns.is_unique
        ), n
        self.data.append((n, x, s))

    def export(self):
        book = Workbook(write_only=True)
        book.properties.creator = "HiMOHub"
        book.properties.title = self.name + " | " + self.title
        guide = book.create_sheet("Guide")
        guide.sheet_view.showGridLines = False
        guide.freeze_panes = "B2"
        guide.sheet_properties.tabColor = "183854"
        for col, w in zip("ABC", [34, 106, 12]):
            guide.column_dimensions[col].width = w
        guide.row_dimensions[1].height = 24
        guide.append(
            [formatted(guide, i, "head") for i in ["Worksheet or note", "Contents", "Rows"]]
        )
        for j, (k, v) in enumerate(self.info, 2):
            guide.row_dimensions[j].height = max(30, 16 * (1 + len(v) // 76))
            guide.append([formatted(guide, k, "key"), formatted(guide, v, "body")])
        for ix, (n, x, s) in enumerate(self.data, len(self.info) + 2):
            sh = book.create_sheet(n)
            c = formatted(guide, n, "key")
            c.hyperlink = Hyperlink(ref="A" + str(ix), location="'" + n + "'!A1", display=n)
            guide.row_dimensions[ix].height = max(28, 16 * (1 + len(s) // 76))
            guide.append([c, formatted(guide, s, "body"), formatted(guide, len(x), "body")])
            sh.freeze_panes = "B2"
            sh.row_dimensions[1].height = 35
            sh.auto_filter.ref = f"A1:{letter(len(x.columns))}{len(x) + 1}"
            sh.sheet_properties.tabColor = "32877B" if ix % 2 else "316690"
            sh.append if False else None
            url = []
            for j, key in enumerate(x.columns, 1):
                name = letter(j)
                obj = x[key]
                if pd.api.types.is_string_dtype(obj) or pd.api.types.is_object_dtype(obj):
                    st = obj.dropna().astype(str)
                    mx = st.str.len().max() if len(st) else 1
                    assert mx < 32767
                    if len(st):
                        assert not st.str.contains(
                            r"[\u3400-\u9fff]|^=|/(?:home|storage|tmp)/|file://"
                        ).any(), (
                            n,
                            key,
                            st[
                                st.str.contains(
                                    r"[\u3400-\u9fff]|^=|/(?:home|storage|tmp)/|file://"
                                )
                            ]
                            .head(2)
                            .tolist(),
                        )
                else:
                    mx = 13
                if key == "source_url":
                    url.append(j - 1)
                sh.column_dimensions[name].width = max(15, min(68, max(mx + 2, len(key) + 3)))
                if re.fullmatch(r"q|q_.+|.+_q|q[2-5]", key):
                    sh.conditional_formatting.add(
                        f"{name}2:{name}{len(x) + 1}",
                        CellIsRule(
                            operator="between",
                            formula=["1E-300", "0.049999999999999999"],
                            fill=PatternFill("solid", fgColor="D1EDE4"),
                        ),
                    )
            sh.append([formatted(sh, k, "head") for k in x.columns])
            v = x.astype(object).where(x.notna(), None)
            for row in v.itertuples(index=False, name=None):
                if url:
                    row = list(row)
                    for j in url:
                        if row[j]:
                            t = row[j]
                            assert t.startswith("https://") and " " not in t, t
                            c = formatted(sh, t, "url")
                            c.hyperlink = t
                            row[j] = c
                sh.append(row)
        dest = file_for(self.k)
        book.save(dest)
        schema = {n: (len(x), len(x.columns)) for n, x, s in self.data}
        schema["Guide"] = (len(self.data) + len(self.info), 3)
        (D / (dest.stem + ".json")).write_text(json.dumps(schema, indent=1))
        print(
            "Built",
            dest.stem,
            len(schema),
            sum(v[0] for v in schema.values()),
            dest.stat().st_size,
            flush=True,
        )


catalog = core("atlas85").drop(columns="test_q")
triads = core("sources")
order = [
    "IFN response",
    "Vascular response",
    "Early response",
    "Cell stress",
    "OSM / HBEGF",
    "Cytotoxicity",
    "S100 response",
    "Cell cycle",
    "CHI3L2 response",
    "IL4I1 / IDO1",
    "Scavenger receptors",
]
names = [
    "IFN",
    "ICAM1",
    "Early",
    "Stress",
    "OSM",
    "Cytotoxic",
    "S100",
    "Cell cycle",
    "CHI3L2",
    "IL4I1",
    "Scavenger",
]
pairnames = [
    ("IFN response", "Vascular response"),
    ("IFN response", "Early response"),
    ("Early response", "Cytotoxicity"),
    ("OSM / HBEGF", "Cytotoxicity"),
]
guide_res = [
    (
        "Programs",
        "ICAM1 refers to the ICAM1 and TNFAIP2 gene set, listed under its original name Vascular response. Early, OSM and CTL denote Early response, OSM / HBEGF and Cytotoxicity, respectively.",
    ),
    (
        "Direction",
        "Intensity is the standardized sum of the two standardized program scores. Bias is their standardized difference, first minus second. A positive bias is towards the first program.",
    ),
]
mapguide = [
    (
        "Organization",
        "Rows record programs in the order shown. Cell and nuclear profiles contribute equally per measured profile to each lineage mean. Ranks range from 0 to 1 and are calculated within a program across measured lineages. Multiply by 100 for percentiles.",
    ),
    (
        "Evidence",
        "A filled dot denotes support at q < 0.05. An open dot marks an eligible analysis below the evidence threshold. Blanks denote insufficient coverage or an analysis outside the tested set. The 15 replicated cross-lineage programs were tested in spatial data.",
    ),
    (
        "Columns",
        "tissue_q and coord_q correspond to bulk recurrence and cross-lineage replication. reversals counts significant pairs of immune lineages in the blood and tissue screen. spatial_q2 tests recurrence in at least two tissues. gut_blood_joint_q tests the seven gut and blood criteria.",
    ),
    (
        "Study data",
        "Supplementary Table 6 provides the full catalogue, source links and estimates across all 258 named subtypes.",
    ),
]


def geo(x):
    return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + x.split("/")[-1]


def accessions():
    key = pd.read_excel(
        old / "Supplementary_Table_1.xlsx",
        sheet_name="Projects",
        usecols=["project", "source_group", "source_url"],
    ).set_index("project")
    ps = defaultdict(set)
    for item in triads.project:
        ps[item].add("Fig. 4")
    for item in ori("source_key").projects:
        for f in item.split("|"):
            ps[f].add("Fig. 6 screening or paired analysis")
    for t in ["bulk_context_sources", "bulk_split_sources", "bridge_sources"]:
        for f in core(t).project.unique():
            ps[f].add("Fig. 4 and bulk transfer analyses")
    for f in core("clinical_bulk").project.unique():
        ps[f].add("Fig. 8F")
    for f in sp("Scope").study.unique():
        if f == "CELLxGENE":
            name = "CELLxGENE/21bbfaec-6958-46bc-b1cd-1535752f6304"
        else:
            name = "GEO/" + f
        ps[name].add("Fig. 7 and Supplementary Fig. 31")
    for f in ["GEO/GSE193677", "GEO/GSE186507", "GEO/GSE100833", "IBDome/10.5281/zenodo.18153919"]:
        ps[f].add("Fig. 8 and Extended Data Fig. 8")
    links = []
    for proj in sorted(ps):
        db, record = proj.split("/", 1)
        if db == "GEO":
            url = geo(record)
        elif db == "IBDome":
            url = "https://doi.org/" + record
        elif proj == "CELLxGENE/21bbfaec-6958-46bc-b1cd-1535752f6304":
            url = "https://cellxgene.cziscience.com/collections/" + record
        else:
            assert proj in key.index, proj
            url = key.loc[proj, "source_url"]
        assert isinstance(url, str) and url.startswith("https://"), (proj, url)
        links.append([proj, db, record, " | ".join(sorted(ps[proj])), url])
    return pd.DataFrame(
        links, columns=["project", "repository_or_study", "record", "analysis", "source_url"]
    )


def maps():
    cols = "T B Plasma NK ILC MonoMac DC Neutrophil Eosinophil Basophil Mast HSPC Platelet Erythroid Endothelial Mural Fibroblast Stellate Adipocyte Chondrocyte Odontoblast Epithelial Mesothelial Melanocyte Cholangiocyte Hepatocyte Cardiomyocyte Microglia Astrocyte Oligodendrocyte OPC Glia Neuron".split()
    lin = core("atlas_lineage")
    for typ, u, v in [("MapA", 1, 43), ("MapB", 44, 85)]:
        x = Book(typ, f"Expression of atlas programs across 33 cell types, rows {u}–{v}", mapguide)
        d = catalog[catalog.row.between(u, v)].copy()
        data = lin[lin.program.isin(d.program)]
        ranks = data.pivot(index="program", columns="lineage", values="rank").loc[d.program, cols]
        x.add(
            "Relative expression",
            (ranks * 100).reset_index(),
            "Heat map in plotting order. Percentiles are calculated within a row. A blank cell indicates a missing mean.",
        )
        x.add(
            "Evidence and gene sets",
            d,
            "Program identifiers, genes, denominators and five evidence columns in plotting order.",
        )
        x.add(
            "Lineage estimates",
            data,
            "Mean, number measured and percentile rank (scale 0 to 1). Cell and nuclear measurements are shown separately and as a pooled estimate.",
        )
        x.export()


def t6():
    x = Book(
        "Table6",
        "Program definitions, cellular distribution, response scores and study sources",
        [
            (
                "Scope",
                "Source links and estimates for Fig. 4, Figs. 6–8, Extended Data Fig. 8 and Supplementary Figs. 31–33. Supplementary Tables 1–5 list the wider resource and earlier collections.",
            ),
            (
                "Unit of analysis",
                "Records include screened datasets and repeated uses of a project. A project, an accession, a source group and an individual are different units. Use the relevant test sheet for its exact denominator.",
            ),
            (
                "Link convention",
                "CELLxGENE URLs lead to the parent collection. Each dataset identifier identifies a project within that collection. For spatial salivary gland data the link identifies the full collection. Supplementary Table 5 lists the constituent datasets.",
            ),
            (
                "Paired studies",
                "The two MSCCR accessions share participants. IBDome is one resource with multiple assays and multiple sampling rules. GSE100833 and MSCCR use different measures of disease activity.",
            ),
            (
                "Missing data",
                "A missing score or a blank test cell denotes insufficient data or an analysis outside the eligible set. Unsupported hypotheses assigned P = 1 in a joint screen remain in its correction family.",
            ),
            (
                "Lineages",
                "T denotes T cells, MonoMac denotes monocytes and macrophages, DC denotes dendritic cells and NK denotes natural killer cells. The partner is the third measured lineage from the same source.",
            ),
            *guide_res,
        ],
    )
    x.add(
        "Study links",
        accessions(),
        "Repository records by use. Follow the accession or the parent collection link. Multiple analyses can refer to a single collection.",
    )
    x.add(
        "Disease codes",
        pd.DataFrame(list(dx.items()), columns=["code", "disease"]),
        "Disease codes used for the bulk expression contrasts. Supplementary Table 1 gives disease labels for the reference projects.",
    )
    x.add(
        "Program catalogue",
        catalog,
        "All 85 gene sets in the order of Supplementary Figs. 32–33. See the source workbooks for definitions of the evidence columns.",
    )
    x.add(
        "Lineage scores",
        core("atlas_lineage"),
        "Mean expression within each of 33 cell types. Ranks are fractions of observed cell types within a program.",
    )
    x.add(
        "Subtype scores",
        ori("cluster_coverage"),
        "All 258 named clusters and 85 programs. Counts reflect measurable profiles for each score, with cells and nuclei reported separately.",
    )
    x.add(
        "Matched sources",
        triads,
        "Matched T cells, monocytes and macrophages and a third lineage. Source and donor eligibility depend on coverage.",
    )
    x.add(
        "Lineage sources",
        ori("source_key"),
        "Source and project identifiers for the lineage comparison. Paired denotes sources held apart at screening. Two contributed eligible blood and intestine comparisons.",
    )
    x.add(
        "Spatial coverage",
        sp("Scope"),
        "Tissue sections by source and group. The primary analysis includes lesion or disease groups. Reference sections enter paired comparisons. Other groups are shown for context.",
    )
    x.add(
        "Projection coverage",
        core("measurement"),
        "Program coverage within each source, lineage and donor triad for the analysis of multivariate response scores.",
    )
    x.add(
        "Projection panels",
        core("panel"),
        "Separate panels of non-overlapping genes for estimating multivariate response scores. The use field marks selected programs.",
    )
    x.add(
        "Projection weights",
        core("weights"),
        "Loadings for the four candidate components fitted to the discovery sources. These were evaluated separately from the four replicated pairwise balances.",
    )
    x.add(
        "Projection spectrum",
        core("eigenvalues"),
        "Observed eigenvalues and null quantiles. Similarity describes the resampled loadings.",
    )
    x.add(
        "Projection tests",
        core("coordination"),
        "Performance of the candidate components. Sources used for fitting are descriptive. The principal test family covers 24 comparisons in the held-out partition.",
    )
    x.add(
        "Projection scores",
        core("coordination_per_source").drop(columns=["source"]),
        "Summary estimates by source group. Use block to look up the corresponding matched source.",
    )
    x.add(
        "Projection support",
        core("support"),
        "Coverage of the component weights within each source.",
    )
    x.add(
        "Gene sets for contrasts",
        core("contrast_genes"),
        "Genes retained per program in each of the 55 comparisons. One comparison lacked sufficient distinct genes.",
    )
    x.add(
        "Contrast tests",
        core("paired_replication"),
        "Replication evaluated by the larger two-sided P value in discovery and held-out sources when both means are positive. Each metric is adjusted across 55 comparisons.",
    )
    x.add(
        "Partition tests",
        core("contrasts"),
        "Estimates separately by partition before combining the replication tests.",
    )
    x.add(
        "Matched comparisons",
        core("contrast_sources"),
        "Program pairs within individual sources. T_M, T_partner and M_partner refer to the two named populations within each donor triad.",
    )
    x.add(
        "Case and control means",
        core("cases_summary"),
        "Tests restricted to cases and study controls. The q_four and q_bias55 fields refer to separate correction families.",
    )
    x.add(
        "Case and control tests",
        core("cases_bias"),
        "Relative balance after stratifying the comparisons by case status.",
    )
    x.add(
        "Source strata",
        core("cases_sources").drop(columns=["source"]),
        "Mean agreement by source and case status.",
    )
    x.add(
        "Source eligibility",
        core("cases_eligibility"),
        "Eligible source strata for analyses restricted to cases or controls.",
    )
    x.add(
        "Gene permutations",
        core("shuffled_genes"),
        "Comparison with 3,999 random partitions of each eligible program pair. The observed grouping and each random grouping use the same source roster.",
    )
    x.add(
        "Source omission intensity",
        core("collapsed_intensity"),
        "Joint intensity after omission of the smaller of two potentially overlapping lung sources.",
    )
    x.add("Source omission bias", core("collapsed_bias"), "Relative bias after the same omission.")
    x.add(
        "Bulk calibration",
        core("calibration"),
        "Study-specific reference means and standard deviations for the four program pairs. The columns genes1 and genes2 list the genes measured in each study.",
    )
    x.add(
        "Bulk split samples",
        core("bulk_split_sources"),
        "Reliability of rankings from non-overlapping panels. Separate sample and donor series can draw on the same study.",
    )
    x.add(
        "Bulk split diagnoses",
        core("bulk_diseases"),
        "Within-disease averages for the split-panel comparison.",
    )
    x.add(
        "Bulk split tests",
        core("bulk_reliability"),
        "Spearman correlations, aggregated within disease. Results across donor series use 17 cohorts covering 11 diagnoses.",
    )
    x.add(
        "Bulk branches",
        core("bridge_members"),
        "Programs retained per branch after removing both members of each tested pair.",
    )
    x.add(
        "Bulk branch estimates",
        core("bridge_sources"),
        "Source-level correlations between the two response coordinates and the remaining branch programs.",
    )
    x.add(
        "Clinical panels",
        core("clinical_panels"),
        "Genes measured for each program in the clinical series.",
    )
    x.add(
        "Clinical tests",
        core("clinical_bulk"),
        "Effect estimates for the 11 endpoints shown in Fig. 8F. Use the project column to recover the corresponding repository record.",
    )
    x.add(
        "Early treatment",
        core("early_treatment"),
        "Baseline and day 3 blood measurements in GSE80060. Separate tests for within-group change and adjusted between-group differences.",
    )
    x.add(
        "Serum panels",
        core("serum_panels"),
        "Gene and protein panels for the analysis of combined serum responses.",
    )
    x.add(
        "Serum scores",
        core("serum_coordinates"),
        "Serum models with and without adjustment for tissue injury, repeated after omitting the transcripts encoding the proteins.",
    )
    x.add(
        "Gut and blood gene sets",
        bl("coverage"),
        "Gene membership in the matched analyses of regional injury and circulating expression.",
    )
    x.add(
        "Matched genes",
        core("matched_gene_panels"),
        "Matched-gene analysis in MSCCR using the same panel as GSE100833.",
    )
    x.add(
        "Gut and blood tests",
        bl("conjunction"),
        "Joint requirement for seven positive associations in two regional and two blood series, including a matched-gene analysis. All 85 programs enter adjustment.",
    )
    x.export()


if __name__ == "__main__":
    t6()
