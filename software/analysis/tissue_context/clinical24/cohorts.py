"""Public follow-up study triage. Counts describe the analysis population in this project unless cited otherwise."""

from model import *

geo = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
pmc = "https://pmc.ncbi.nlm.nih.gov/articles/"
pm = "https://pubmed.ncbi.nlm.nih.gov/"


def row(name, disease, material, origin, follow, access, decision, url=""):
    return dict(
        study=name,
        disease=disease,
        material=material,
        index_status=origin,
        endpoint=follow,
        availability=access,
        decision=decision,
        source=url or geo + name,
    )


cohorts = [
    row(
        "GSE186582",
        "Crohn disease",
        "Ileum",
        "Resection with inflamed ileum or ileal margin",
        "6-month postoperative Rutgeerts grade",
        "Public GEO matrix and clinical annotation",
        "S63. Surgery precedes outcome. Month 6 biopsy is concurrent. No later remission follow-up.",
    ),
    row(
        "BIOSTOP",
        "Ulcerative colitis",
        "Rectal mucosa",
        "Anti-TNF withdrawal or continued therapy in remission",
        "Two years with event biopsies, 163 participants",
        "Article specifies sequencing data on request",
        "Priority. No open participant-level outcome and expression linkage verified.",
        pmc + "PMC13467011/",
    ),
    row(
        "CEASE",
        "Crohn disease",
        "Ileal or colonic mucosa",
        "Microscopic remission at anti-TNF withdrawal",
        "Three-year relapse confirmed by endoscopy",
        "Conference report, 785 transcripts",
        "Priority. No open linked expression matrix verified. Case biopsies selected at subsequent recurrence site.",
        pmc + "PMC12605988/",
    ),
    row(
        "Mount Sinai Toronto",
        "Ulcerative colitis",
        "Rectosigmoid",
        "Endoscopic healing with or without histologic activity",
        "Retrospective symptomatic and endoscopic worsening",
        "Article and supplementary material",
        "Priority. No verified open link of participant RNA to event and censoring times. Maintenance regimens vary.",
        pmc + "PMC9351979/",
    ),
    row(
        "Shah et al.",
        "Crohn disease",
        "Neoterminal ileum",
        "Histology in 113 patients with postoperative i0 endoscopy",
        "Time to imaging or endoscopic recurrence at i2b or higher",
        "Published histological cohort",
        "Clinical context only. No linked RNA matrix located.",
        pm + "39007494/",
    ),
    row(
        "E-MTAB-8322",
        "Rheumatoid arthritis",
        "Synovium",
        "Includes sustained remission",
        "Paper also examines flare on treatment tapering",
        "Public study metadata and deposited single-cell data",
        "No flare-time field in local SDRF. Do not link separate clinical outcomes to sequenced patients without a key.",
        "https://www.nature.com/articles/s41591-020-0939-8",
    ),
    row(
        "E-MTAB-14213",
        "Rheumatoid arthritis",
        "Synovium",
        "Includes remission",
        "No verified prospective flare annotation",
        "Local SDRF available",
        "No flare or relapse columns in local sample annotations.",
        "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14213",
    ),
    row(
        "GSE169360",
        "Ulcerative colitis",
        "Mucosa",
        "Remission on study labels",
        "Remission duration and relapse status, 19 evaluable",
        "Public expression and outcome fields",
        "Previous S59. Exclude seven participants without recorded outcomes. Not a new validation cohort.",
    ),
    row(
        "GSE128682",
        "Ulcerative colitis",
        "Mucosa",
        "Fourteen remission cases",
        "Cross-sectional clinical groups",
        "Public expression and status",
        "Shares two linked publications with GSE169360. No independent event validation.",
    ),
    row(
        "GSE122612",
        "Rheumatoid arthritis",
        "Blood CD4 T cells",
        "Drug withdrawal",
        "Flare times in 44 participants",
        "Public matrix and clinical annotation",
        "Previous S59. Blood only.",
    ),
    row(
        "GSE30768",
        "Psoriasis",
        "Skin",
        "Week 12 after treatment",
        "Four selected relapsers with flare biopsies",
        "Public matrix and clinical annotation",
        "Previous S58. No non-relapser comparison.",
    ),
    row(
        "GSE100833",
        "Crohn disease",
        "Intestinal mucosa",
        "Week 6 disease status by segment",
        "Week 22 disease status",
        "Public expression and site annotations",
        "Previous S57. Fixed-visit endpoint, no exact event times.",
    ),
    row(
        "GSE112366",
        "Crohn disease",
        "Ileum",
        "Week 8 endoscopic score",
        "Maintenance week 44 endoscopic score",
        "Public expression and score annotation",
        "Previous S57. Fixed-visit endoscopy.",
    ),
    row(
        "GSE139179",
        "Crohn disease",
        "Intestinal mucosa",
        "Week 26 site-specific endoscopy",
        "Week 52 site-specific endoscopy",
        "Public matrix and score annotation",
        "Previous S57. Limited quiet-site sample size.",
    ),
    row(
        "GSE224758",
        "Ulcerative colitis",
        "Rectosigmoid",
        "Active disease or healthy control",
        "No remission-to-event follow-up",
        "Public series metadata",
        "Not eligible.",
    ),
    row(
        "GSE282122",
        "Inflammatory bowel disease",
        "Gut",
        "Before and after anti-TNF therapy",
        "Local inflammation labels",
        "Public matrix and site annotations",
        "Cell-level discovery cohort. No verified subsequent recurrence time.",
    ),
]
save(cohorts, "cohorts")
study = pd.read_table(R / "source_registry/tables/studies.tsv")
m = pd.read_pickle(D.parent / "follow/private/meta.pkl")
title = "post.?op|remission|relapse|flare|recu[r]|sustained|antibod.+withdraw|withdrawal"
ann = "relapse|time.to.flare|postoperative|durable remission|recurrence|remission duration|follow.up status"
a = study[study.title.str.contains(title, case=False, na=False)]
b = m[m.characteristics_json.str.contains(ann, case=False, na=False)].groupby("project").size()
cand = pd.DataFrame(index=sorted(set(a.project) | set(b.index)))
cand.index.name = "project"
cand["title_match"] = cand.index.isin(a.project)
cand["matching_observations"] = b.reindex(cand.index, fill_value=0)
cand["reviewed_above"] = [k.split("/")[-1] in {x["study"] for x in cohorts} for k in cand.index]
save(cand.reset_index(), "screen")
print(len(study), len(a), m.project.nunique(), len(b), len(cand))
