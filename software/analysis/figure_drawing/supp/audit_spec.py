from plan import *

old = json.load(open("prior.json"))
a = pd.read_table(base / "clinical_and_agent_studies" / "release/All_panels29.tsv")
titles = {(i.destination, i.destination_panel): i.title for i in a.itertuples()}
for L, t in zip(
    "ABCDEF",
    [
        "Program sources",
        "Epithelial stress",
        "S100 response",
        "Individual transcripts",
        "Stress without A8/A9",
        "S100 without A8/A9",
    ],
):
    titles["X7", L] = t
titles["S18", "O"] = "RFLNB q < 0.05"
rows = []
nt = "Descriptive"
t = "Two-sided t test"
w = "Two-sided Welch test"
s = "Two-sided Spearman test"
h = "Two-sided regression with HC3 errors"
d = "Two-sided paired DeLong test"
c = "Two-sided regression with participant-clustered errors"
p = "Two-sided paired t test"
b = "Participant bootstrap"
l = "Logistic regression, two-sided Wald test"
y = "Patient-weighted AUROC contrasts, two-sided normal test"
z = "BH q values by contrast in source tables"
g = "Each group is summarized separately"


def spec(fig, letters, test, n, tables, q="Not tested", note="Aggregate estimates only"):
    for idx, L in enumerate(letters):

        def val(x):
            parts = x.split("|")
            return parts[idx] if len(parts) > 1 else x

        src = val(tables).split()
        assert all(m in keys[fig].split() for m in src), (fig, L, src)
        rows.append(
            (
                fig,
                L,
                titles[fig, L],
                val(test),
                val(n),
                val(q),
                fig + ".xlsx / " + ", ".join(src),
                val(note),
            )
        )


spec(
    "S2",
    "ABCDE",
    nt,
    "7,012,992 / 52,382|3,452,055 / 123,645|299,491 / 82,954|1,066,000 / 251,704|273,106 / 56,325",
    "Pdensity",
    note="Cells / nuclei. Projection bounds and counts. Full grids archived separately",
)
spec(
    "S2",
    "FGHIJ",
    "One-sided signed rank, larger assay P, BH over 5",
    "89|89|58|53|54",
    "Pspecificity Pannotation_tests",
    "P=0.000122|P=0.000061|P=0.000061|P=0.003906|P=0.000488",
    "Source summaries across the two assays",
)
spec(
    "S2",
    "KLMNO",
    "One-sided signed rank, larger assay P, BH over 300",
    "12 markers per lineage",
    "Pidentity",
    "53 of 60 expected pairs at q<0.05",
)
spec(
    "S2",
    "PQR",
    nt,
    "5 lineages|5 lineages|22 combinations",
    "Pspecificity|Pspecificity|Psame_tissue",
)
spec(
    "S12",
    "A",
    "Directional partial conjunction, both tails",
    "1,301 settings",
    "Ttissue_platform",
    "139 q<0.05",
)
spec(
    "S12",
    "BCDEFG",
    "Directional cross-platform conjunction, both tails",
    "465 eligible settings",
    "Ttissue_platform Ttransfers",
    "64 q<0.05",
    "Panel subset of platform screen",
)
spec(
    "S12",
    "HIJ",
    "Study contrasts with directional partial conjunction",
    "Studies per setting in table",
    "Ttransfers Ttissue_platform",
    z,
)
spec(
    "S12",
    "KLMN",
    "Cross-reference conjunction, both tails",
    "612 settings",
    "Tcontrols",
    "75 q<0.05",
    "Healthy and study controls",
)
spec(
    "S18",
    "A",
    "Directional partial conjunction across diseases and sources",
    "3,034 tests",
    "Ppc_disease",
    "10 q<0.05",
)
spec("S18", "BC", h, "Donors per study in table", "Precurrent", z, "CD 1 and CD 2 share one source")
spec(
    "S18",
    "DEFJK",
    "Two-sided Mann–Whitney U",
    "287|206|256|258|29",
    "Pannotation_tests Pgroups",
    "P=8.157e-6|P=3.491e-7|P=2.237e-8|P=4.057e-12|P=1.451e-5",
    "Donors. Nominal P and adjusted q in table",
)
spec(
    "S18",
    "GHI",
    h,
    "1,619 gene and identity combinations in screen",
    "Psingles Pgene_pc",
    z,
    "ETV7 and all M6 genes by study",
)
spec("S18", "L", h, "Donors per project in table, 26 in CD 3", "Pgoblet", z)
spec(
    "S18",
    "MN",
    "Two-sided partial rank correlation",
    "266|66",
    "Pannotation_tests",
    "P=5.321e-5|P=0.04872",
    "Donors",
)
spec("S18", "O", h, "8 annotated genes, three comparisons", "Pgoblet_genes", z)
spec(
    "X6",
    "AB",
    "Directional conjunction for expression, two-sided source t tests for coordination",
    "85 programs, 77 tissue, 37 cellular, 53 coordination",
    "Matlas Ppc_disease Mscreen Gtree",
    "11, 4 and 15 programs at q<0.05",
    "Evidence categories overlap",
)
spec("X1", "A", t, "53 programs", "Mscreen", "15 replicated at q<0.05", "Equal source weights")
spec(
    "X1",
    "BC",
    "One-sided empirical test, BH across 57 programs",
    "999 gene sets, 136 donor records across 13 sources",
    "Mmatched Mmatched_studies Mdistributions",
    "q=0.014|q=0.014",
    "Source difference q=0.172|Source difference q=0.304",
)
spec("X1", "D", t, "66 held-out tests", "Msubtypes Msubtype_studies", z)
spec(
    "X1",
    "EF",
    t,
    "13 sources|9 sources",
    "Mlineages Msubtype_arms",
    "IFN q=0.001|IFN q=0.004",
    "BH over nine comparisons per resolution",
)
spec(
    "X1",
    "GHIJ",
    "Adjusted rank correlation",
    "13|10|9|9",
    "Msubtype_studies Mexamples",
    "Descriptive example",
    "Donors. One gene allocation shown",
)
spec("S36", "A", nt, "135 patients in 9 cohorts", "Bscope Bcovariance")
spec(
    "S36",
    "B",
    "Upper-tail within-source permutation",
    "4,999 permutations",
    "Bspectrum Bweights",
    "q=0.001 for first rank",
    "BH over five ranks",
)
spec(
    "S36",
    "CDEF",
    "Two-sided partial Pearson test|Two-sided partial Pearson test|Two-sided partial Pearson test|Two-sided Pearson test",
    "8 diagnoses, 3 reserved cohorts|162 SLE participants|94 CD participants|3 reserved cohorts",
    "Breplication Bscope",
    z + "|q<0.001|q<0.001|" + z,
)
spec("S36", "G", t, "57 spatial records", "Bspatial Bdecay", z)
spec("S36", "H", l, "873 and 879 participants", "Bodds", z)
spec(
    "S36",
    "IJK",
    nt,
    "873|879|879",
    "Bfrozen Bextreme|Bfrozen Bextreme|Bauc",
    note="Trial participants",
)
spec(
    "S36",
    "LMN",
    "Two-sided Pearson test across visits",
    "297|137|By arm and visit",
    "Bstability",
    z,
)
spec("S36", "O", c, "65 and 48 participants", "Bvisits", z)
spec("X2", "A", nt, "11 diagnoses", "Gcoherence Gtree Gcohorts")
spec(
    "X2",
    "BC",
    t,
    "10–11 diagnoses|13 sources",
    "Gsummary|Gcell_summary",
    "Early stress q<0.001|Early stress q=0.002",
)
spec(
    "X2",
    "DFGH",
    s,
    "55 associations|101 patients|65 patients|77 patients",
    "Gclinical",
    z + "|q<0.001|q=0.003|q=0.002",
    "BH over 55 tests",
)
spec(
    "X2",
    "E",
    l,
    "Three induction cohorts",
    "Ginteractions",
    "UC week 8 active q=0.001, interaction q=0.535",
)
spec(
    "S76",
    "ABC",
    nt,
    "43 programs × 8 tissues|42 programs × 8 tissues|1 program in skin",
    "Aatlas Aroster",
    note="Summed expression by lineage, source-weighted equally",
)
spec(
    "X3",
    "AB",
    nt,
    "12 pairs each",
    "Kgenes Kroster Kheat",
    note="Study-level summaries, no patient-level heat map",
)
spec(
    "X3",
    "CDEF",
    s,
    "12 pairs each",
    "Kcoupling Kgenes",
    "P<0.001|P=0.071|P=0.983|P=0.063",
    "Nominal P. The bootstrap tests compare correlations",
)
spec(
    "S48",
    "ABC",
    p + " and study t tests",
    "176 treated people, seven studies",
    "Rcounts Rcontrasts Raverage",
    "See study estimates|See mean estimates|q=0.0018",
    "Equally weighted studies for pooled contrasts",
)
spec("S48", "DEF", "Visit means and t intervals", "33|14|8", "Rprofiles", note="Participants")
spec("S48", "G", w + " and study t tests", "4 trials", "Rarms Rinteraction", z)
spec(
    "S48",
    "HIJKL",
    p,
    "55 participants|27 participants|50 participants|11 participants|Study-specific n in table",
    "Rcontrasts Raverage Rlong|Rlong|Rresponders|Rresponders|Rscaled Rfractions",
    z + "|q=0.046|" + z + "|" + z + "|" + z,
)
spec(
    "S43",
    "AB",
    nt,
    "9 specimens|24 sample records",
    "Icoverage",
    note="Exemplar field. Coverage only",
)
spec(
    "S43",
    "C",
    t,
    "6 colon and 18 kidney specimens",
    "IpriorAffectedMixing",
    "q=0.021, 0.036, <0.001, <0.001",
)
spec(
    "S43",
    "DE",
    t,
    "9 colon and 24 kidney specimens, as available",
    "Icells",
    z + "|Kidney q=0.000014, colon q=0.69",
)
spec("S43", "F", t, "9 colon specimens", "IcolonPairs", z)
spec(
    "S43",
    "GHI",
    nt,
    "1 section",
    "Igenes IregionalN",
    note="Exemplar. Gene panels and coverage only",
)
spec("S43", "JK", t, "By source and score", "Ishifts IregionalN|Iassociations IaverageR", z)
spec("S43", "LM", p, "13 donors|13 or 21 donors", "IskinSeries Ilesion", z)
spec(
    "S62",
    "ABCD",
    p,
    "16, 11, 14 and 16 participants|16 participants|Varies by subtype|14 and 16 participants",
    "Ceffects Cevidence Cnetwork|Cdepth|Ceffects Crisk|Cdepth",
    z,
)
spec("S62", "E", c, "56 sites, 32 patients", "Ceffects", z)
spec("S62", "F", "Colocalization posterior", "Per locus", "Crisk", "H4 posterior, no P test")
spec("S62", "GH", w, "73 cases, 30 controls in test set", "Cmethyl CCpGs", z)
spec("S62", "IJK", t, "6 specimens", "Cspace Crings", z + "|q=0.006|q=0.13")
spec(
    "S78",
    "ABCD",
    s,
    "16|16|14|Per comparison in table",
    "Vcells Vmarkers",
    "q=0.007|q=0.014|q=0.016|" + z,
    "People, averaging eligible sites",
)
spec(
    "S78",
    "EF",
    b + ", 20,000 stratified draws",
    "35 participants, 44 segments",
    "Vvalidation Vcontrast",
    z,
)
spec("S78", "GH", nt, "1 section", "Vscope Vmarkers", note="Exemplar. Study coverage only")
spec("S78", "I", p, "21 participants", "Vskin", "q=0.048")
spec("S78", "JK", h, "55 participants", "Vtissue Vmarkers", z)
for L, n in zip(["ADG", "BEH", "CFI"], [9, 12, 5]):
    spec(
        "S39",
        L,
        p,
        str(n) + " donor pairs",
        "Fpaired Fcoverage",
        z,
        "BH for scores and genes separately",
    )
spec("S39", "JKL", nt, "9|12|5", "Fsource", note="Donor pairs, transcript shares")
spec("S40", "AB", "Two-sided Pearson correlation", "67|19", "Hcohorts", "P=0.060|P=0.604")
spec("S40", "C", "Wilson intervals", "9 series", "Hcohorts")
spec(
    "S40",
    "DEF",
    "Two-sided HC3 regression, inverse-variance pooling",
    "Cohort-specific n in table",
    "Hpair_slopes Hpooled",
    "Pooled q=0.004",
    "Three pooled contrasts",
)
spec("S40", "GH", c, "56|56 total and 29 low blood", "Hwithin Hsites", z)
spec("S40", "I", nt, "59 at week 6, 47 at week 22", "Hsegment_transitions Hgroup_followup")
spec("S40", "JKL", h, "49|40|49 and 40", "Hfollowup", "q=0.008|q=0.008|" + z)
spec(
    "S52",
    "A",
    c,
    "39 reference samples, 26 reference participants",
    "Qeffects Qcounts Qprograms",
    z,
)
spec(
    "S52",
    "BCDE",
    c,
    "198 records, 155 people",
    "Qmatched Qserum Qgap",
    "See adjusted estimates|See adjusted estimates|RNA vs serum q=0.00024|See adjusted estimates",
    "Biopsy and serum measured on the same day",
)
spec("S52", "F", p, "9 and 15 participants", "Qlongitudinal", z)
spec("S52", "G", w, "73 patients, 30 controls", "Dcontrasts Dreference Dweights", z)
spec(
    "S52",
    "HIJKL",
    p,
    "73|73|By visit|73|35",
    "Dfollow Dcontrasts Dinteraction",
    z,
    "Paired patients",
)
spec(
    "X4",
    "A",
    "Ridge fit",
    "275 biopsies, 190 people",
    "Eweights Egenes",
    "Estimation only",
    "Coefficients in table are unscaled",
)
spec(
    "X4",
    "BCD",
    nt,
    "543|147|543, including 147 in remission",
    "Eauc Eroc",
    note="External tissue-only evaluation in people",
)
spec(
    "X4",
    "E",
    d,
    "543, 147 in remission",
    "Egain Eauc",
    "P vs M, all participants q=0.0019",
    "BH across six primary contrasts",
)
spec(
    "X4",
    "FGHI",
    nt + "|" + nt + "|" + c + "|" + c,
    "451 people, 1,089 biopsies",
    "Eregional Egenes Edeviations",
    "Not tested|Not tested|" + z + "|" + z,
    "Person-centered site contrasts",
)
spec(
    "X4",
    "J",
    b,
    "451, 124 in remission",
    "Eranks",
    "95% bootstrap intervals",
    "One site pair per participant",
)
spec(
    "X5",
    "AB",
    d,
    "472/131 blood, 519/143 CRP, 110/32 stool|95, 119, 131 and 131",
    "Egain Ematched Ematched_auc",
    z,
    "Full/remission participants per assay|Alternative definitions and sampling rules",
)
spec(
    "X5",
    "CDEFGH",
    y,
    "397|397|397|131|131|131",
    "Ebudget|Ebudget|Ebudget|Esampling|Esampling|Esampling",
    z + "|IBD q<0.001|IBD q<0.001|" + z + "|IBD q=0.002|IBD q=0.029",
    "Average over possible biopsy draws",
)
spec(
    "S65",
    "ABC",
    nt,
    "24 and 63|6 and 4|2 and 12",
    "Jfollow_counts",
    note="Previously involved and other segments",
)
spec("S65", "D", c, "111 sites in 70 people", "Jhistory Jtx_history", z)
spec("S65", "E", "Two-sided exact paired sign-flip test", "12 people, 8 ties", "Jwithin", "P=0.125")
spec("S65", "F", nt, "See visit counts", "Jfollow_counts", note="Site sets overlap")
spec(
    "S65",
    "GH",
    c,
    "111 sites in 70 people, subsets by source",
    "Jtx_history Jfollow_genes",
    "No RNA q<0.05 in full screen",
    "BH over 15 RNA comparisons per selection",
)
spec(
    "X7",
    "ABC",
    w,
    "80 programs|11 gut, 18 skin|11 gut, 19 skin",
    "Acontrasts Astudies",
    "30 q<0.05|q<0.001|q=0.764",
    "Equal source weights, BH over 2,462",
)
spec(
    "X7",
    "DEF",
    w,
    "By transcript|10 gut, 17 skin|11 gut, 18 skin",
    "Amembers Aweights",
    "See transcript q values|q<0.001|q=0.107",
    "Separate count-based screen",
)
spec(
    "X7",
    "G",
    "Within-study Spearman correlation",
    "8 skin and 2 synovial series",
    "Kcoupling Kgenes Kroster",
    "Estimate only",
    "Paired changes, two series share a GEO record",
)
spec(
    "X7",
    "H",
    "Two-sided exact sign test",
    "8 skin and 2 synovial series",
    "Ksign",
    "q=0.016, 0.500",
)
spec(
    "X7",
    "I",
    b,
    "Two same-drug comparisons",
    "KRNA Kcoupling",
    "q=0.055, 0.078",
    "BH across eight contrasts. Secondary comparisons",
)
spec("X8", "AB", c, "50 people|451 people", "Kinjury Kmatchedgenes", z)
spec(
    "X8",
    "CDE",
    s,
    "472 paired participants",
    "Kblood",
    z + "|q<0.001|q=0.501",
    "BH across 108 correlations",
)
spec(
    "X8",
    "FG",
    b,
    "472 people|67, 63, 51 and 64 people",
    "Kbloodtests|Krepeat Krepeatgenes",
    z,
    "Repeated sampling of participants",
)
spec(
    "X9",
    "ABC",
    nt,
    "147 in remission|472 people|472 people",
    "Edistribution Eauc|Edistribution Eboxes|Edistribution Eboxes",
    note="Participant counts and distribution summaries",
)
spec(
    "X9",
    "DEF",
    d,
    "472|131|45 UC, 86 CD",
    "Egain Eauc Ematched Ematched_auc Eroc",
    "q<0.001|q<0.001|q<0.001 and 0.016",
    "Patients with matched blood and tissue RNA",
)
spec(
    "X9",
    "G",
    nt,
    "32 people in remission",
    "Elocal Ediscordance",
    note="28 higher, 4 lower scores in active biopsies",
)
spec("X9", "H", t, "189 people, 32 in remission", "Elocal", z)
spec("X9", "I", d, "107 ileum, 87 rectum", "Esite", "q=0.014 and 0.018")
spec(
    "X9",
    "JKL",
    y,
    "114 people, 41 UC and 73 CD",
    "Ebudget",
    "Estimated AUROC|Pooled q=0.002|Pooled q<0.001",
    "BH over 12 contrasts",
)
spec(
    "S94",
    "ABCDEFGH",
    p,
    "19|19|19|70|70|70|13|6",
    "Ymeans Ychange Ygenes Ylongitudinal",
    "q<0.001|q=0.018|q<0.001|q=0.011|q<0.001|q<0.001|IFN q=0.001|IFN q=0.271",
    "Participants with paired visits",
)
spec("S94", "I", w, "13 vs 6", "Ycontrast", "All q>0.05")
spec("S94", "J", l, "331 people, 21 events", "Ycolectomy", "Adjusted S100 q=0.277, A8/A9 q=0.208")
spec(
    "S95",
    "AB",
    nt,
    "20 tasks per class|60+60 by language, 70+50 by operations",
    "Uscores Utasks",
    note="Wilson intervals for task completion",
)
spec(
    "S95",
    "C",
    "Two-sided exact McNemar test",
    "120 paired tasks",
    "Upairs",
    "Single vs team q=0.00218",
    "BH across three pairwise comparisons",
)
spec(
    "S95",
    "DEFG",
    nt,
    "120 tasks per mode",
    "Uscores Utasks",
    note="Task identifiers are artificial benchmark labels",
)
audit = pd.DataFrame(rows, columns="figure panel scope test n p_or_q source note".split())
audit = pd.concat([audit[audit.figure == f].sort_values("panel") for f in keys])
for k in keys:
    letters = "".join(audit[audit.figure == k].panel)
    assert letters == "".join(sorted(l for f, l in titles if f == k)), (k, letters)
if __name__ == "__main__":
    print(len(audit), "panels")
