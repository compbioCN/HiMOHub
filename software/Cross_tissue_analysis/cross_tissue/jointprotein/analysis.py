from pathlib import Path
import pandas as pd,numpy as np,docx,re,hashlib,os
from scipy.stats import ttest_ind,t,false_discovery_control,fisher_exact
from itertools import combinations
D=Path(__file__).resolve().parent
os.chdir(D)
def save(o,s):o.to_csv(s+'.tsv',sep='\t',index=False,float_format='%.10g')
sets=pd.read_table('../../clinical_and_agent_studies/biology29/public/Inflammation29_genes.tsv')
mods={k:set(sets.loc[sets.program==k,"gene"]) for k in ['IFN','S100']}
assert [len(v) for v in mods.values()]==[29,28] and not set.intersection(*mods.values())
allgenes=set.union(*mods.values())
blood=pd.read_table('../protein/recurrent_blood.tsv').set_index('gene')
cls=docx.Document(next(D.glob('*MOESM6*.docx')))
code={int(re.findall(r'\d+',r.cells[0].text)[0]):dx for dx,tab in zip(['fHP','IPF'],cls.tables) for r in tab.rows[2:] if 'Prot' in r.cells[0].text}
x=pd.read_excel(next(D.glob('129*.xlsx')))
d=x.iloc[:,10:32].apply(pd.to_numeric,errors='coerce')
grp=np.array([code[int(v.split('-')[-1])] if 'Prot-' in v else 'Control' for v in d.columns])
assert [(grp==p).sum()for p in ['IPF','fHP','Control']]==[5,10,7]
print(x.shape,x.Species.value_counts().iloc[:3],d.isna().sum().sum())
d=d.where(d>0)
d=np.log2(d)
d=d.sub(d.median())
d=d.where(x.Species.eq('Homo sapiens'),axis=0).groupby(x['Master Gene Symbol']).median().dropna(how='all')
# Gene-level comparison on subjects, without imputing absent signals.
records=[];res=[]
for dx in ['IPF','fHP']:
 a=d.iloc[:,grp==dx];b=d.iloc[:,grp=='Control']
 n,m=a.count(1),b.count(1)
 good=(n>=np.ceil(.7*a.shape[1]))&(m>=5)
 v=a.var(1)/n;w=b.var(1)/m
 se=np.sqrt(v+w);df=(v+w)**2/(v*v/(n-1)+w*w/(m-1))
 effect=a.mean(1)-b.mean(1)
 z=pd.DataFrame(dict(diagnosis=dx,n1=n,n0=m,effect=effect,lo=effect-se*t.ppf(.975,df),hi=effect+se*t.ppf(.975,df),p=2*t.sf(np.abs(effect/se),df))).loc[good].dropna()
 z['q']=false_discovery_control(z.p)
 z.index.name='gene';records.append(z.reset_index())
 for nm,genes in mods.items():
    idx=d.dropna().index.intersection(sorted(genes))
    vals=d.loc[idx].sub(d.loc[idx].mean(1),axis=0).mean(0)
    case=vals[grp==dx].to_numpy();ctrl=vals[grp=='Control'].to_numpy()
    together=np.r_[case,ctrl]
    delta=case.mean()-ctrl.mean()
    perms=np.array(list(combinations(range(len(together)),len(case))))
    fresh=together[perms].sum(1)
    sim=fresh/len(case)-(together.sum()-fresh)/len(ctrl)
    ci=ttest_ind(case,ctrl,equal_var=False).confidence_interval()
    res.append([dx,nm,len(idx),'|'.join(idx),delta,*ci,np.mean(np.abs(sim)>=abs(delta)-1e-12)])
u=pd.DataFrame(res,columns='group program coverage genes effect lo hi p'.split())
u['q']=false_discovery_control(u.p);save(u,'programs')
print(u.to_string(index=False))
z=pd.concat(records).merge(blood[['q','sign']].rename(columns={'q':'blood_q','sign':'blood_sign'}),left_on='gene',right_index=True,how='left')
z['program']=z.gene.map({g:m for m,l in mods.items()for g in l})
save(z,'lung_all');save(z[z.gene.isin(allgenes)],'lung_IFN_S100')
print(z.groupby('diagnosis').size())
print(z[z.gene.isin(allgenes)&(z.q<.05)].to_string(index=False))
print(z[(z.q<.05)&(z.blood_q<.05)].to_string(index=False))
