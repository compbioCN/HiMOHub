def enhance(src):
    return src.replace(
        "save('methods',methods)",
        """for row in methods:
 if row['analysis']=='Custom contrasts':
  row.update(precomputed='User-selected groups and features',on_request='Two-sided Welch or complete-pair t test with 95% CI and BH adjustment over testable features',scope='At least three observations per arm or three complete pairs. Manual selections do not adjust for covariates.')
method('GSE103027','Separate GenomeStudio and BMIQ comparisons','Disease and paired inflammatory status within each scale','Biopsies are averaged per donor within groups. Do not combine deposited value scales.')
method('PXD007535','Two pools of saliva peptide measurements','Within-pool differences in log₂(light/heavy)','Both signals must be positive. Ratio rows retain the light row index. Sample codes identify specimens.')
method('My data · RNA','85 programs and 258 reference profiles','Average centered gene ranks and marker-based Spearman similarity','Cluster means for matching. RNA expression profiles for scoring. All user data remain in the browser.')
method('My data · matrices','Local file import','Sample PCA and two-group comparisons with BH correction','Supply comparable transformed measurements or raw RNA or 16S counts. Repeated donor IDs are averaged within arm.')
save('methods',methods)""",
    )
