from prep import *

rows = []


def entry(k, name, disease, material, n, obs, design, endpoint, interpretation):
    rows.append(
        dict(
            study="GSE" + k,
            cohort=name,
            disease=disease,
            material=material,
            people=n,
            observations=obs,
            design=design,
            endpoint=endpoint,
            interpretation=interpretation,
            source="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE" + k,
        )
    )


entry(
    "119136",
    "Nasal GPA",
    "Granulomatosis with polyangiitis",
    "Nasal brushing",
    32,
    32,
    "Cross-sectional. Includes 13 inactive, 9 never involved and 10 active.",
    "Prior nasal involvement and current activity",
    "History comparison only. No prospectively dated flare.",
)
entry(
    "278888",
    "Food reintroduction",
    "Eosinophilic esophagitis",
    "Esophageal biopsy",
    10,
    25,
    "Ten paired high and low eosinophil sites after food reintroduction. Five also have baseline elimination diet samples.",
    "Spatial contrasts at recurrence and changes from remission",
    "No corresponding nonrecurring group. High and low sites differ in anatomical distribution.",
)
entry(
    "169360",
    "Mucosal remission",
    "Ulcerative colitis",
    "Mucosal biopsy",
    19,
    19,
    "Remission with 9 subsequent events and 10 censored participants.",
    "Recorded remission duration and relapse",
    "Index before relapse. Previous S59 series, restricted transcript panel.",
)
entry(
    "115770",
    "MUPPITS-1",
    "Asthma",
    "Nasal lavage",
    101,
    101,
    "First cold visit 1a, used in study analysis.",
    "29 exacerbations and 72 colds without exacerbation",
    "Early illness sampling. Treatment with systemic corticosteroids followed sampling in cases.",
)
entry(
    "192861",
    "MUPPITS-2",
    "Asthma",
    "Nasal lavage",
    279,
    279,
    "Randomization with known treatment arm, follow-up and event counts.",
    "334 exacerbations during 254.26 person-years",
    "Pretreatment trial outcome. Same trial as GSE292059. No assumed remission.",
)
entry(
    "292059",
    "MUPPITS-2",
    "Asthma",
    "Nasal lavage",
    108,
    176,
    "All labelled respiratory illness visits.",
    "72 exacerbations and 104 colds without exacerbation",
    "Association with illness phenotype. Same trial as GSE192861. Limited overlap of visit dates.",
)
entry(
    "292059",
    "MUPPITS-2 paired subset",
    "Asthma",
    "Nasal lavage",
    38,
    76,
    "Week 8 without illness label paired to earliest available numbered illness visit after week 8.",
    "11 exacerbations and 27 colds without exacerbation",
    "Subset of illness analysis. Unnumbered colds excluded. No direct observation of symptom-free remission.",
)
pd.DataFrame(rows).to_csv(O / "Return27_cohorts.tsv", sep="\t", index=False)
