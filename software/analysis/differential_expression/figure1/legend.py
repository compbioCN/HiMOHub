from pathlib import Path
import pandas as pd
from shutil import copyfile

d = Path(__file__).resolve().parent
src = d.parents[1] / "multiomics" / "overview"
copyfile(src / "tissue_key.tsv", d / "tissue_key.tsv")
fig = [
    (
        "specimens.tsv",
        "Anatomical overview of 260 projects in 240 source groups. Labels show the number of named profiles. Oral combines gingiva, oral mucosa and dental pulp. Joint combines synovium, joint fluid and cartilage. Lung includes airway samples. Panel E includes all sample groups.",
        "Descriptive",
    ),
    (
        "Tcell_paired.tsv",
        "Changes in the fraction of recovered T cells carrying each atlas label, in percentage points. Each donor contributed at least 40 named T cells per site. In total, 377,616 T cells came from 64 donors with Crohn disease with paired blood and ileum (IBDverse) and 14 donors with paired blood and cerebrospinal fluid (CSF). Five had multiple sclerosis (GSE138266) and nine had inflammatory demyelinating disease of the central nervous system (GSE194078). The latter series also included two controls who were excluded. Samples were paired within project and source group. Within each donor and site we summed counts for clusters with identical annotation names, yielding 14 labels from 16 T cell clusters. The FGFBP2 label combines T.07 and T.10. Points show mean paired differences and bars show 95% confidence intervals. Two-sided paired t tests were adjusted by Benjamini–Hochberg across all 28 comparisons. Four labels had q < 0.05 at both sites and an absolute mean shift of at least three points in either site after excluding the heterogeneous LEF1 label from display. The correction retains that label. The two site comparisons use different cohorts. Gene symbols identify clusters and do not indicate measured changes in individual genes.",
        "Two-sided paired t test, BH over 28 comparisons",
    ),
    (
        "map_labels.tsv",
        "Integrated UMAP of 23,031,807 named cell and nucleus profiles in 33 classes and four separate within-lineage UMAPs. All 26 epithelial, 16 T cell, 17 monocyte and macrophage, and 19 fibroblast clusters are included. Colours in shared bins are weighted by profile counts. Short labels point to the most abundant cluster for each displayed phenotype. The cluster key retains all original annotations. T.06 is shown by cluster ID because its transcriptional features vary by site. MKs, megakaryocytes. HSPCs, haematopoietic stem and progenitor cells. OPCs, oligodendrocyte precursor cells. AT1 and AT2, type I and II alveolar cells. EC, enterochromaffin cells. PT, proximal tubule. TAL, thick ascending limb. TEM, effector memory. Mφ, macrophages.",
        "Descriptive",
    ),
    (
        "assays.tsv",
        "The study registry includes 3,151 assay records across 25 assay labels and eight broad categories. The counts describe registered assays. A study can have several assay records. The 379 single-cell and single-nucleus records include the 260 projects in the named atlas. DNAme, DNA methylation.",
        "Descriptive",
    ),
    (
        "tissue_key.tsv",
        "Counts by specimen group. Each equal-angle sector represents one specimen group. Within a sector the green and violet arcs show the fractions of single cells and nuclei, respectively. The left ring includes respiratory, gastrointestinal, oral and skin samples. The right ring includes the other 16 specimen groups and 1,086,806 named profiles without a recorded site. A total of 94 recorded specimen labels mapped to 33 groups. Totals are rounded. BAL, bronchoalveolar lavage. CSF, cerebrospinal fluid.",
        "Descriptive",
    ),
]
pan = []
stats = []
readme = [
    "# Figure 1. The human inflammation atlas and paired T cell composition across anatomical sites",
    "",
]
for k, (file, leg, method) in zip("ABCDE", fig):
    pan.append(["F1", "F1" + k, "figure1/" + file, leg])
    stats.append(["F1" + k, "figure1/" + file, method, leg])
    readme += ["**" + k + "**  " + leg, ""]
pd.DataFrame(pan, columns=["figure", "panel", "data", "legend"]).to_csv(
    d / "panels.tsv", sep="\t", index=False
)
pd.DataFrame(stats, columns=["panel", "data", "test", "detail"]).to_csv(
    d / "stats.tsv", sep="\t", index=False
)
readme += [
    "## Data lineage",
    "",
    "Paired analyses use the named-profile family matching sample and cluster count tables. The three source projects were [IBDverse](https://cellxgene.cziscience.com/e/0e5c75da-7bc9-4a2c-83fc-ef1e378bd5f9.cxg/), [GSE138266](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138266) and [GSE194078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194078). Only donors with resolved identifiers and count data were paired. In GSE138266, all retained pairs had MS sample labels. In GSE194078 the source diagnosis is used at the series level, without assigning a narrower diagnosis.",
    "",
    "Only sites with at least ten eligible blood pairs enter the two-site analysis. Tcell_paired.tsv gives all 28 tested effects including the LEF1 label. The mean and intervals are in percentage points. The file also supplies signed-rank tests and percentile bootstrap intervals. Tcell_by_cluster.tsv keeps the 16 original T cell clusters separate and applies a separate 32-test BH correction. Tcell_sources.tsv gives project-specific estimates and raw tests, including small projects outside the two qualifying sites. The expression profiles excluded by the reference atlas named-cluster selection never enter any figure.",
    "",
    "F1.pdf and panels/F1A.pdf to F1E.pdf are vector documents with 600 dpi embedded atlas images. See checks/files.tsv and checks/flags.tsv for print checks.",
    "",
    "## Rebuild in the original workspace",
    "",
    "```bash",
    "cd differential_expression/figure1",
    "source ../../multiomics/env.sh",
    "python3 -B paired.py",
    "python3 -B figure.py",
    "python3 -B legend.py",
    "```",
    "",
]
(d / "README.md").write_text("\n".join(readme))
