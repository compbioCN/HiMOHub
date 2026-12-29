"""Run python -B check_source_data.py ../Source_Data on the eight supplied workbooks."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
import subprocess
if not __debug__:
    raise SystemExit('Checks require assertions. Run without the -O option.')
directory=Path(sys.argv[1]).resolve()
checks=Path(__file__).resolve().parent/'Additional_checks'
for workbook,folder,label in [
    ('Fig1','coverage','Figure 1'),
    ('Fig3','recurrence','Figure 3'),
    ('EDFig5','lineage_audit','Extended Data Figure 5'),
    ('SupFig20','tissue','Supplementary Figure 20')]:
    print(label,flush=True)
    subprocess.run([sys.executable,'-B',str(checks/folder/'verify.py'),str(directory/(workbook+'.xlsx'))],check=True)
def table(n, sheet):
    return pd.read_excel(directory/f'SupFig{n}.xlsx',sheet_name=sheet)
def close(x,y):
    np.testing.assert_allclose(x,y,rtol=2e-7,atol=1e-14)
def fdr(frame, by=None):
    for group in ([frame] if not by else (g for _,g in frame.groupby(by))):
        close(stats.false_discovery_control(group.p),group.q)

src=table(4,'CD_Weights')
test=table(4,'DE_Test_family')
fdr(test,'fold')
for _,row in test.loc[test.contrast=='MonoMac_difference'].iterrows():
    x=src[(src.fold==row.fold)&(src.analysis==row.analysis)].MonoMac_difference
    if len(x)!=row.sources:
        raise ValueError('Unexpected number of source groups')
    t=stats.ttest_1samp(x,0)
    close([x.mean(),t.pvalue,*t.confidence_interval()],[row.estimate,row.p,row.lo,row.hi])
print('Supplementary Figure 4. Source-level contrasts, two-sided t-tests, intervals and within-fold adjustment passed.')

pairs=table(7,'IJK_Pairs')
test=table(7,'IJK_Skin_tests')
fdr(test)
for label,group in pairs.groupby('axis'):
    close(group.lesion-group.reference, group.change)
    x=group.change
    row=test[(test.axis==label)&(test.term=='Adjacent')].iloc[0]
    t=stats.ttest_1samp(x,0)
    close([len(x),x.mean(),t.pvalue,*t.confidence_interval()],[row.n,row.beta,row.p,row.lo,row.hi])
print('Supplementary Figure 7. Skin paired contrasts, two-sided tests, intervals and full adjustment passed.')

ranks=table(11,'GH_Matched_ranks')
test=table(11,'GH_Blood_gut')
fdr(test)
for context,group in ranks.groupby('context'):
    for program in ('S100','IFN'):
        r=stats.pearsonr(group['blood_'+program],group['gut_'+program]).statistic
        row=test[(test.context==context)&(test.program==program)].iloc[0]
        close([len(group),r],[row.people,row.estimate])
print('Supplementary Figure 11. Correlations from the joint ranks and adjustment of the reported P values passed.')

gaps=table(15,'CD_AUROC_gaps')
test=table(15,'EF_Gap_differences')
fdr(gaps,'match_remote')
fdr(test,'match_remote')
close(gaps.same-gaps.other,gaps.difference)
for _,row in test.iterrows():
    x=gaps[(gaps.study==row.study)&(gaps.match_remote==row.match_remote)].set_index('panel')
    close(x.loc[row.panel,'difference']-x.loc[row.reference,'difference'],row.difference)
print('Supplementary Figure 15. All AUROC gaps, contrasts of gaps and family-specific adjustment passed.')

