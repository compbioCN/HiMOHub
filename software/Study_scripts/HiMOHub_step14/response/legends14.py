import pandas as pd

p = []
s = []


def add(code, key, legend, test, detail, source=None):
    p.append(["S17", "S17" + code, "response/" + key + ".tsv", legend])
    s.append(["S17" + code, test, "response/" + (source or key) + ".tsv", detail])


add(
    "A",
    "replication",
    "Skin change minus matched blood change in E-MTAB-14509. A, adalimumab (28 patients). U, ustekinumab (32 patients). W1 and W12, weeks 1 and 12. Each score is the mean percentile rank of measured genes among 14,400 shared genes. All 26 programs with at least 80% of members measured are shown. Bold labels mark same-direction differences in both treatments at week 12.",
    "Two-group directional conjunction",
    "Paired two-sided t tests were converted to one-sided P values for each direction. We took the larger P across the two arms, doubled the smaller result across directions and capped it at 1. BH over 26 programs and two visits. No program qualified in both arms at week 1. The last column gives week 12 q values. Both arms belong to one study.",
)
for c, drug, n, ef, lo, hi in [
    ("B", "adalimumab", 28, "−36.13", "−47.77", "−24.49"),
    ("C", "ustekinumab", 32, "−21.45", "−32.48", "−10.42"),
]:
    add(
        c,
        "member_change",
        f"Within-sample CHI3L2 percentile rank in skin and whole blood before treatment and after 1 and 12 weeks of {drug}. Means and 95% confidence intervals across {n} matched patients. Visits are equally spaced for display.",
        "Paired t test",
        f"Week 12 change in skin minus change in blood was {ef} percentile points (95% CI {lo} to {hi}). BH across 96 exploratory tests of eight members, two arms, two visits and three contrasts including each tissue separately.",
    )
add(
    "D",
    "clinical",
    "Within-treatment rank correlations with week 12 improvement in the Psoriasis Area and Severity Index (PASI). Program denotes the CHI3L2-associated response. Its historical name, Astrocyte inflammatory response, refers to the discovery annotation. The expression score in skin does not identify astrocytes. Skin and blood share 60 participants. Ext., week 12 PASI75 status in 71 independent GSE117239 participants. Dots mark BH q < 0.05. The dash marks an unavailable target.",
    "Stratified rank permutation",
    "Mean centered ranks divided by arm size, pooled across arms. Two-sided tests used 99,999 permutations within each treatment or dose. BH across 104 program tests, then 32 follow-up tests for eight measured genes at two visits in both tissues. In the separate study, BH across 29 eligible programs and separately seven shared members. Skin program ρ = −0.518, q = 0.00416. In the extension, ρ = −0.314, q = 0.0825. Each platform measured eight of ten members with seven shared.",
    "clinical_members",
)
add(
    "E",
    "external_dots",
    "Week 12 CHI3L2 change in GSE117239 participants who did or did not achieve PASI75, a reduction of at least 75% in PASI. The lines denote medians. Measurements span etanercept and the 45 and 90 mg ustekinumab groups.",
    "Stratified rank permutation",
    "50 responders and 21 nonresponders. Treatment and dose stratified rank correlation ρ = −0.325, two-sided P = 0.00654. BH over seven shared program genes. This association is concurrent with response.",
    "extension_members",
)
for c, loc in [("F", "skin"), ("G", "blood")]:
    add(
        c,
        "discovery_dots",
        f"Change in CHI3L2 percentile rank in {loc} against week 12 PASI improvement. Purple, adalimumab. Green, ustekinumab. Each dot is one patient. Negative PASI improvement indicates worsening.",
        "Stratified rank permutation and paired jackknife",
        "Rank correlations in skin and blood were −0.490 and 0.095. Skin minus blood was −0.585 (95% CI −0.943 to −0.226, q = 0.0299). Paired jackknife within each treatment arm, t reference with 58 degrees of freedom, BH over 16 gene-by-visit differences. Panel q values come from the 32 tests in D.",
        "clinical_gap",
    )
add(
    "H",
    "controlled_changes",
    "CHI3L2 change under active treatment minus placebo with 95% confidence intervals. Red, psoriasis skin at week 12 in GSE201827 and GSE69967. Blue, ulcerative colitis colon at week 6 and Crohn’s disease ileum at week 8. The skin comparison requires paired lesion samples. The concurrent nonlesional samples used in other panels are optional here.",
    "Two-sided Welch tests of paired changes",
    "Secukinumab, 38 treated and 24 placebo, −25.42 percentile points (95% CI −32.41 to −18.43). Tofacitinib, 8 and 3. Golimumab, 42 and 23. Ustekinumab, 67 and 39. BH across 32 tests. The wide interval for tofacitinib reflects three controls.",
)
add(
    "I",
    "cochange_summary",
    "Nine strongest associations by BH q between within-patient changes in CHI3L2 and other programs in treated skin or gut. Points and bars show pooled rank correlations and 95% confidence intervals. Hyaluronan turnover is highlighted. Up to 313 paired observations from seven projects.",
    "Random-effects synthesis of Spearman correlations",
    "Last selected visit per active arm. Arms within each project were combined by inverse variance on the Fisher z scale. Between-source variance by DerSimonian and Laird with modified Hartung–Knapp intervals. BH across 53 programs with four or more sources. Programs containing CHI3L2 were excluded.",
)
add(
    "J",
    "cochanges",
    "Perivascular matrix organization and CHI3L2 changes in eight skin arms and two intestinal arms. Points are arm-level Spearman correlations with approximate Fisher 95% confidence intervals. Numbers indicate the ustekinumab dose in mg.",
    "Exploratory random-effects meta-regression",
    "Skin, 204 pairs across five projects. Gut, 109 pairs across two projects. Site difference on Fisher z scale −0.665 (95% CI −0.982 to −0.347). Modified Hartung–Knapp test with five residual degrees of freedom. BH across 49 programs with both gut projects and at least three skin projects. This comparison did not pass BH correction. Diagnosis, tissue and treatment differ across projects.",
    "site_interaction",
)
for d, k, h in [(p, "panels", "figure panel data legend"), (s, "stats", "panel test data detail")]:
    pd.DataFrame(d, columns=h.split()).to_csv(k + ".tsv", sep="\t", index=False)
pd.DataFrame(
    [
        dict(
            figure="S17",
            question="哪些皮损分子变化伴随银屑病改善，血液能否同步反映？",
            title="银屑病皮损中的 CHI3L2 变化与临床改善同步",
            english_title="Clinical improvement and local CHI3L2 changes in psoriasis",
            summary="60 名配对患者中，治疗第 12 周有 11 个程序在两种治疗下均显示皮肤与血液的变化差异。皮损 CHI3L2 相关程序变化与 PASI 改善相关（ρ = −0.518，q = 0.0042）。CHI3L2 单基因的相关在皮损为 −0.490，在血液为 0.095，配对差 q = 0.030。另一项 71 人的研究中，CHI3L2 降幅与 PASI75 应答相关（q = 0.030），整个程序未通过校正（q = 0.082）。7 个治疗项目共 313 条配对观察中，CHI3L2 与干扰素反应同步变化（合并 ρ = 0.589，q = 0.0017）。",
        )
    ]
).to_csv("results.tsv", sep="\t", index=False)
