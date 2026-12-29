"""Explore whether IFN and immediate early coordination persist in patients only."""
from screen import *
roster=read(O/'Module28_roster.tsv')
m=read(M/'projects.tsv')
Y,C=data({p:G[p] for p in ['PF004','PF001']})
cases=[];out=[]
for I in roster.itertuples():
 if I.fold=='Set aside': continue
 u,h=get(I);a=u[0]
 meta=m[m.project.eq(I.project)].iloc[0]
 info=dict(source=I.source,project=I.project,tissue=I.tissue,partner=I.partner,fold=I.fold)
 cases.append(dict(**info,block=I.block,profiles=I.profiles,n=I.n,cases=a.reference_class.eq('case').sum(),controls=a.reference_class.eq('control').sum(),other=(~a.reference_class.isin(['case','control'])).sum(),sample_diagnoses='|'.join(sorted(set(a.diagnosis_code)-{''})),registry_codes=meta.registry_codes,title=meta.title,url=meta.url))
 for mode in ['case','control']:
  z=a.reference_class.eq(mode)
  if z.sum()<8:continue
  ids=[l[z] for l in h];K=[cov(t[z]) for t in u]
  if min(z.sum()-np.linalg.matrix_rank(k) for k in K)<3:continue
  Zres=[]
  ok=np.ones(6,bool)
  for ix,k in zip(ids,K):
   q=Y[ix];r,b=resid(np.nan_to_num(q),k)
   ok&=b&np.isfinite(q).all(0)&(C[ix].mean(0)>=.1)
   Zres.append(r.reshape(len(ix),2,3))
  if not ok.all():continue
  same=np.mean([cross(Zres[i],Zres[j]) for i,j in [(0,1),(0,2),(1,2)]],axis=0)
  mixed=np.mean([(Zres[i].mean(-1)*Zres[j].mean(-1)[:,::-1]).sum(0).mean() for i,j in [(0,1),(0,2),(1,2)]])
  out.append(dict(**info,reference=mode,n=z.sum(),IFN=same[0],Early=same[1],within=same.mean(),mixed=mixed,difference=same.mean()-mixed))
df=pd.DataFrame(cases);print(df.groupby('fold')[['n','cases','controls','other']].sum())
save(df,'index')
d=pd.DataFrame(out);save(d,'case_studies')
stats=[]
for fold,t in d.groupby('fold'):
 for key,h in t.groupby('reference'):
  if len(h)<4: continue
  for tag in ['IFN','Early','within','mixed','difference']:
   m,a,b,p=calc(h[tag]);stats.append(dict(fold=fold,reference=key,measure=tag,n=h.n.sum(),sources=len(h),mean=m,lo=a,hi=b,p=p))
 paired=t.pivot(index='source',columns='reference',values=['IFN','Early','within','mixed','difference']).dropna()
 if len(paired)<4 or t.reference.nunique()<2: continue
 for tag in ['IFN','Early','within','mixed','difference']:
  m,a,b,p=calc(paired[tag,'case']-paired[tag,'control']);stats.append(dict(fold=fold,reference='case minus control',measure=tag,n=t[t.source.isin(paired.index)].n.sum(),sources=len(paired),mean=m,lo=a,hi=b,p=p))
z=pd.DataFrame(stats);z['q']=z.groupby('fold').p.transform(bh)
print(z.round(4).to_string(index=False));save(z,'cases')
