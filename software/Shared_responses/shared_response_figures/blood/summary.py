from prepare import *
from scipy.stats import false_discovery_control
s=pd.read_table(out/'estimates.tsv')
sources={
 'regional_IBDome':("regional","IBDome",None),
 'regional_MSCCR':("regional","MSCCR",None),
 'gut_MSCCR':('burden','MSCCR','Gut'),
 'gut_GSE100833':('external_burden','GSE100833 baseline','Gut'),
 'paired_MSCCR':('burden','MSCCR','Gut minus blood'),
 'paired_GSE100833':('external_burden','GSE100833 baseline','Gut minus blood'),
 'paired_identical':('identical_genes','MSCCR','Gut minus blood')}
a=markers[['program_name','coordination']].copy()
for key,(fam,study,measure) in sources.items():
 d=s[(s.family==fam)&(s.study==study)]
 if measure:d=d[d.outcome==measure]
 a=a.join(d.set_index('program')[['beta','lo','hi','p','q']].add_prefix(key+'_'))
cols=list(sources)
a['n_assessed']=a[[k+'_p' for k in cols]].count(axis=1)
a['all_positive']=a[[k+'_beta' for k in cols]].gt(0).all(axis=1)
a['p_conjunction']=a[[k+'_p' for k in cols]].max(axis=1).where(a.all_positive,1)
a['q_conjunction']=false_discovery_control(a.p_conjunction)
a['supported']=a.q_conjunction<.05
print(a[a.supported][['p_conjunction','q_conjunction']])
a.to_csv(out/'conjunction.tsv',sep='\t',float_format='%.10g',na_rep='NA')
families=s.groupby('family').agg(tests=('p','size'),programs=('program','nunique'),significant=('q',lambda x:(x<.05).sum()))
families.loc['interaction','programs']=len(set(s.query('family=="interaction"').program)|set(s.query('family=="interaction"').outcome))
families.to_csv(out/'families.tsv',sep='\t')
assert a.supported.sum()==5 and len(a)==85
