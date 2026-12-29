"""Create the public accession crosswalk without participant identifiers."""

from build import Book, R, read, new, pd, np


def geo(code):
    return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + code.split("/")[-1]


def doi(code):
    return "https://doi.org/" + code


def main():
    b = Book(
        "Supplementary_Table_5",
        "Supplementary Table 5 | Study sources for tissue, protein, regulatory, spatial and metabolic analyses",
        [
            (
                "Scope",
                "Figures 7 and 8, Extended Data Figs. 5 and 6 and Supplementary Figs. 23–25. See Supplementary Tables 1–4 for the broader atlas, definitions and registry. Each worksheet names the corresponding panels and links to the public source.",
            ),
            (
                "Counting units",
                "Projects can share participants or controls. Several accession records can represent one study. Cell and spot counts measure observations, not people. Use source counts for the tissue reconstruction and the denominator for each contrast in the corresponding Source Data workbook.",
            ),
            (
                "CELLxGENE",
                "The project identifier specifies a dataset within the linked parent collection. For the salivary gland dataset, 11 dataset identifiers together contributed 18 units.",
            ),
            (
                "Access and reuse",
                "A link to a study, collection or article identifies the public source of the analyzed files. Author-level summary results were used for the genetic comparisons.",
            ),
        ],
    )

    def add(name, df, note):
        assert df.source_url.str.startswith("https://").all()
        b.tab(name, df, note)

    s = read("organ/sources")
    q = pd.read_table(R / "reference_atlas/release/projects.tsv")
    x = (
        s.assign(project=s.projects.str.split("|", regex=False))
        .explode("project")
        .merge(q[["project", "title", "url"]], on="project", how="left", validate="m:1")
        .rename(columns={"url": "source_url"})
    )
    x = x.drop(columns=["projects", "donors", "in_previous", "in_NMF"]).rename(
        columns={"panel": "source_set"}
    )
    x.insert(0, "figure", "Fig. 7A–G")
    assert x.project.nunique() == len(x) == 71 and x.source.nunique() == 59
    add(
        "Atlas sources",
        x,
        "The 71 contributing projects belong to 59 source groups. Matched denotes 26 donor-based sources and Additional denotes 33 pooled sources. Fig7.xlsx, Sources reports donor denominators where available.",
    )
    ibd = doi("10.5281/zenodo.18153919")
    tab = [
        [
            "Fig. 8A,B",
            "Psoriatic skin",
            "PXD021673",
            "Skin proteome",
            "5 lesions and 5 healthy controls",
            "Supplementary workbook, sheets S1 and S2",
            "Fig8.xlsx",
            doi("10.1371/journal.pone.0240956"),
        ],
        [
            "Fig. 8A,B",
            "Psoriatic skin",
            "PXD021673",
            "Skin proteome",
            "Same study as preceding row",
            "Direct workbook link",
            "Fig8.xlsx",
            "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0240956.s003",
        ],
        [
            "Fig. 8A–D",
            "Ulcerative colitis",
            "PMC6350310",
            "Colonic mucosal proteome",
            "17 untreated cases and 15 healthy controls",
            "Additional file 2. The same ratios contribute to C and D.",
            "Fig8.xlsx",
            doi("10.1186/s12014-019-9224-6"),
        ],
        [
            "Fig. 8C",
            "IBDome",
            "10.5281/zenodo.18153919",
            "Intestinal RNA",
            "50 participants for within-visit injury slopes",
            "Clinical and tissue RNA tables",
            "Fig8.xlsx",
            ibd,
        ],
        [
            "Fig. 8D",
            "MSCCR",
            "GSE193677",
            "Intestinal RNA",
            "451 participants for within-visit injury slopes",
            "Biopsy expression and pathology annotation",
            "Fig8.xlsx",
            geo("GSE193677"),
        ],
        [
            "Fig. 8E,F",
            "IBDome",
            "10.5281/zenodo.18153919",
            "Tissue RNA and serum proteins",
            "156 participants, 104 with CD and 52 with UC",
            "One visit per participant",
            "Fig8.xlsx",
            ibd,
        ],
        [
            "Supplementary Fig. 23A,B",
            "Fibrotic lung",
            "PMC13853923",
            "Lung proteome",
            "5 IPF cases, 10 fHP cases, 7 shared non-ILD controls",
            "Files 6 and 7. Control tissue was obtained from lung cancer resections.",
            "SupFig23.xlsx",
            doi("10.1186/s12931-026-03903-z"),
        ],
        [
            "Supplementary Fig. 25A,B",
            "IBDome",
            "10.5281/zenodo.18153919",
            "Intestinal RNA",
            "156 participants as in Fig. 8E,F",
            "Metabolic transcript associations with the IFN and S100 programs",
            "SupFig25.xlsx",
            ibd,
        ],
    ]
    add(
        "Tissue and serum",
        pd.DataFrame(
            tab,
            columns="figure study accession material sample_scope source_detail source_data source_url".split(),
        ),
        "Tissue proteomics, RNA associations with injury and paired tissue and serum models. Repeated rows refer to different uses of the same study.",
    )
    v = new("fig8/panel_b_key")
    v.insert(0, "figure", "Fig. 8B")
    v["source_url"] = v.project.map(geo)
    add(
        "RNA study groups",
        v,
        "The ten skin and six gut columns in Fig8.xlsx include two accessions contributing to Skin 8. n1 and n0 use the units specified for each contrast.",
    )
    a = (
        read("regulation/atac_condition")[
            ["project", "job", "tissue", "contrast", "n_case", "n_control"]
        ]
        .drop_duplicates()
        .copy()
    )
    a.insert(0, "figure", "Extended Data Fig. 5, ATAC conditions")
    a["source_url"] = a.project.map(geo)
    assert len(a) == 19 and a.project.nunique() == 8
    x = pd.DataFrame(
        [
            [
                "Extended Data Fig. 5A,B",
                "GEO/GSE243917",
                "Synovial ATAC",
                "Rheumatoid arthritis synovium",
                "Myeloid vs T cells in 10 paired donors. Other lineages have 7–10 pairs as available.",
                np.nan,
                np.nan,
                geo("GSE243917"),
            ],
            [
                "Extended Data Fig. 5C,D",
                "S-BSST2922",
                "IBDverse",
                "Gut and blood cell contexts",
                "Interaction summaries for 61,115 tests plus colocalization and eQTL summaries.",
                np.nan,
                np.nan,
                "https://www.ebi.ac.uk/biostudies/studies/S-BSST2922",
            ],
        ],
        columns=a.columns,
    )
    add(
        "Regulation",
        pd.concat([x, a]),
        "EDFig5.xlsx. The paired chromatin tests and the condition contrasts draw on overlapping material in GSE243917. The genetics analyses use summary statistics.",
    )
    a = read("spatial/RNA_scope")
    a["source_url"] = a.study.map(geo)
    z = pd.read_table(R / "study_harmonization/multi/gland_donors.tsv").query('status=="case"')
    q = pd.read_excel(
        R / "tissue_comparison/Submission/Supplementary_Table_4.xlsx", sheet_name="Study index"
    )
    z = (
        z.groupby("project", as_index=False)
        .size()
        .rename(columns={"size": "units"})
        .merge(
            q[["project", "source_url"]].drop_duplicates(), on="project", how="left", validate="1:1"
        )
    )
    assert len(z) == 11 and z.units.sum() == 18 and z.source_url.nunique() == 1
    a.loc[a.study == "CELLxGENE", "source_url"] = z.source_url.iloc[0]
    a.insert(0, "figure", "Extended Data Fig. 6A–D")
    a.insert(1, "primary_analysis", a.group.isin(["lesion", "disease"]))
    assert (
        a.loc[a.primary_analysis, "spots"].sum() == 80197
        and a.loc[a.primary_analysis, "sections"].sum() == 77
    )
    add(
        "Spatial RNA",
        a,
        "EDFig6.xlsx. Rows marked TRUE contributed to A and B. D compares paired skin specimens. Condition-specific unit counts can overlap.",
    )
    z.insert(0, "figure", "Extended Data Fig. 6A,B")
    add(
        "Salivary gland",
        z,
        "Dataset identifiers for the salivary gland collection listed under Spatial RNA. Counts describe the same 18 study units.",
    )
    y = (
        read("spatial/IF_specimens")
        .query('target!="PanCK"')
        .groupby(["project", "target"], as_index=False)
        .agg(units=("record", "nunique"), fields=("fovs", "sum"), cells=("cells", "sum"))
    )
    y.insert(
        0,
        "figure",
        y.project.map(
            {
                "GSE234713": "Extended Data Fig. 6F,G",
                "GSE283625": "Extended Data Fig. 6F,H",
                "GSE314158": "Extended Data Fig. 6E,F,I",
            }
        ),
    )
    y["tissue"] = ["Colon I, mucosa", "Colon II, colectomy", "Psoriatic skin"]
    y["source_url"] = y.project.map(geo)
    add(
        "Spatial proteins",
        y,
        "EDFig6.xlsx. CD45 and pan-cytokeratin were measured alongside the named immune marker. Cell totals count segmented records.",
    )
    u = read("protein/sources")
    g = u[~u.study.isin(["PXD007535", "PXD080484"])].copy().rename(columns={"url": "source_url"})
    g.loc[g.study.eq("IBDome"), "source_url"] = ibd
    g.insert(
        0,
        "figure",
        np.where(g.type == "Protein", "Supplementary Fig. 24A", "Supplementary Fig. 24B"),
    )
    g.insert(1, "source_data", "SupFig24.xlsx")
    add(
        "Circulating assays",
        g,
        "Source files for protein and metabolite recurrence. Maximum contrast sizes may exceed counts for a specific assay. Serum or plasma assays can share controls.",
    )
    h = (
        read("metabolism/circulation")
        .groupby(["study", "disease", "material", "case_n", "control_n"], as_index=False)
        .size()
        .rename(columns={"size": "biochemical_groups"})
    )
    h = h.merge(
        g[["study", "source_url"]].drop_duplicates(), on="study", how="left", validate="m:1"
    )
    assert len(h) == 6 and h.study.nunique() == 5
    h.insert(0, "figure", "Supplementary Fig. 25C")
    add(
        "Metabolite groups",
        h,
        "SupFig25.xlsx. Group-level analyses use the same five studies as Supplementary Fig. 24B. CD and UC share a control group. Blood and intestinal tissue measurements are from different cohorts.",
    )
    b.done()


if __name__ == "__main__":
    main()
