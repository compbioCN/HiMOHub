"""Reconstruct study-summary inference from released edge correlations. Uses no donor-level data."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy import stats
O=Path(__file__).resolve().parent/'public'
a=pd.read_table(O/'all_tests.tsv')
assert a.groupby(['project','triad','tissue']).size().eq(54).all()
a=a[a.measured].copy()
summaries=[]
for label,sub in [('Canonical',a[a.canonical & a.primary]),('Linked article',a[a.canonical & a.primary & a.citation]),('All canonical partners',a[a.canonical]),('Additional lineages',a[~a.canonical])]:
    for how in (['Raw'] if label=='Additional lineages' else ['Raw','Matched']):
        d=sub.copy()
        for metric in ['intensity','bias']:
            cols=[e+'_'+metric for e in ('ab','ac','bc')]
            values=d[cols].values
            if how=='Matched':values=values*d[[v+'_weight' for v in cols]].values
            assert np.isfinite(values).all()
            d[metric]=values.mean(axis=1)
        fields=['intensity','bias']
        z=d.groupby(['project','triad','tissue'])[fields].mean().groupby(level=0).mean()
        gap=(z.intensity-z.bias).values
        signs=np.array(list(itertools.product((-1,1),repeat=len(gap))))
        exact=np.mean(np.abs(signs@gap)>=abs(gap.sum())-1e-12)
        lo,hi=stats.ttest_1samp(gap,0).confidence_interval()
        summaries.append(dict(group=label,metric=how,projects=len(z),positive=sum(gap>0),intensity=z.intensity.mean(),bias=z.bias.mean(),delta=gap.mean(),lo=lo,hi=hi,p_exact=exact))
report=pd.DataFrame(summaries)
ref=pd.read_table(O/'replication.tsv')
assert ref[['group','metric']].equals(report[['group','metric']])
for k in report.columns[2:]:np.testing.assert_allclose(ref[k],report[k],atol=1e-9)
print(report.to_string(index=False))
