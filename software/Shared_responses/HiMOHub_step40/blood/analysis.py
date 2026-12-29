"""Program-level regional injury, patient-level blood and biopsy differences, external follow-up."""
from prepare import *
import statsmodels.api as sm
from scipy import stats
from scipy.linalg import qr
from itertools import combinations
rows=[]; cover=[]; saved={}
def write(data,name):
 data.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.10g',na_rep='NA')
def z(df):
 return (df-df.mean())/df.std(ddof=0)
def zr(df):return z(df.rank())
def norm(df,ref):
 return (df-df.loc[ref].mean())/df.loc[ref].std(ddof=0)
def getgenes(cal,name,subset=genes):
 av=set.intersection(*[set(s.columns[(s.std(ddof=0)>0)&s.notna().all()]) for s in cal])
 use={}
 for k,g in genes.items():
  l=[v for v in subset.get(k,[]) if v in av]
  ok=len(l)>=max(4,2*len(g)/3)
  if ok:use[k]=l
  cover.append(dict(panel=name,program=k,coordination=markers.coordination[k],target=len(g),kept=len(l),eligible=ok,genes='|'.join(l),missing='|'.join(sorted(set(g)-set(l)))))
 return use
def score(df,ref,gl):
 w=norm(df[sorted(set(sum(gl.values(),[])))],ref)
 r=norm(pd.DataFrame({k:w[g].mean(axis=1,skipna=False) for k,g in gl.items()}),ref)
 assert np.isfinite(r).all().all()
 return r
def onefit(y,d,**meta):
 assert d.index.equals(y.index)
 a=sm.add_constant(d,has_constant='add').astype(float)
 assert np.isfinite(a).all().all() and np.isfinite(y).all() and np.linalg.matrix_rank(a)==a.shape[1]
 fit=sm.OLS(y,a).fit(cov_type='HC3',use_t=True)
 rows.append(dict(**meta,people=len(y),beta=fit.params.iloc[1],lo=fit.conf_int().iloc[1,0],hi=fit.conf_int().iloc[1,1],p=fit.pvalues.iloc[1]))
def within(study,d,expr):
 key=['pid','visit_key','site']
 a=d[key+['injury']].join(expr).groupby(key,as_index=False).mean()
 a=a.loc[a.groupby('visit_key').site.transform('size')>1]
 assert a.groupby('visit_key').pid.nunique().max()==1
 nv=a[['pid','visit_key']].drop_duplicates().groupby('pid').size()
 w=1/a.groupby('visit_key').pid.transform('size')/a.pid.map(nv)
 assert np.allclose(w.groupby(a.pid).sum(),1)
 def demean(f):return f-f.groupby(a.visit_key).transform('mean')
 Z=demean(pd.get_dummies(a.site,dtype=float))
 sel=qr(Z.to_numpy(),pivoting=True,mode='economic')[2][:np.linalg.matrix_rank(Z)]
 X=pd.concat([demean(a.injury),Z.iloc[:,sel]],axis=1)
 assert np.linalg.matrix_rank(X)==X.shape[1]
 for k in expr:
  fit=sm.WLS(demean(a[k]),X,weights=w).fit(cov_type='cluster',cov_kwds={'groups':a.pid},use_t=True)
  rows.append(dict(family='regional',study=study,program=k,people=len(nv),visits=a.visit_key.nunique(),sites=len(a),discordant=a.loc[a.groupby('visit_key').injury.transform('nunique')>1,'pid'].nunique(),beta=fit.params.iloc[0],lo=fit.conf_int().iloc[0,0],hi=fit.conf_int().iloc[0,1],p=fit.pvalues.iloc[0]))
 saved[study+'_regional']=a
def paired(study,gut,blood,dose,cov,prefix=''):
 assert gut.index.equals(blood.index) and gut.index.equals(cov.index) and gut.index.equals(dose.index)
 assert gut.index.is_unique and gut.columns.equals(blood.columns)
 saved[study]=(gut,blood,dose,cov)
 A,B,h=zr(gut),zr(blood),zr(dose.rename('severity'))
 X=pd.concat([h,cov],axis=1)
 for k in gut:
  for outcome,v in [('Gut',A[k]),('Blood',B[k]),('Gut minus blood',A[k]-B[k])]:
   onefit(v,X,family=prefix+'burden',study=study,program=k,outcome=outcome)
  for adj,C in [('Base',cov),('Activity',X)]:
   onefit(B[k],pd.concat([A[k],C],axis=1),family=prefix+'coupling',study=study,program=k,outcome=adj)
 selected=[k for k in gut if markers.coordination[k]=='Replicated']
 if 'change' not in study:
  for k1,k2 in combinations(selected,2):
   onefit(A[k1]-B[k1]-A[k2]+B[k2],X,family='interaction',study=study,program=k1,outcome=k2)
def msccr(m,Y,B):
 d=m.dropna(subset=['nancy']).copy()
 d['visit_key']=d.pid
 d['injury']=d.nancy/4
 within('MSCCR',d,Y)
 s=d.loc[d.pid.isin(B.index)]
 kg=['pid','site']
 meta=s.groupby('pid').first()
 bysite=s.groupby(kg).nancy.mean().reset_index()
 counts=bysite.groupby('pid').site.size()
 freq=pd.crosstab(bysite.pid,bysite.site).div(counts,axis=0)
 cov=pd.concat([meta.dx.eq('UC').rename('uc'),meta.demographics_gender.eq('Female').rename('female'),meta.study_eligibility_age_at_endo.astype(float),counts.rename('count'),freq.drop(columns='Rectum')],axis=1).astype(float)
 gut=Y.loc[s.index].groupby([s.pid,s.site]).mean().groupby(level=0).mean()
 dose=bysite.groupby('pid').nancy.mean()
 assert len(gut)==472
 paired('MSCCR',gut,B.loc[gut.index],dose,cov)
 msk=s.groupby('pid').site.size().eq(counts)&counts.ge(2)
 a=s[s.pid.isin(msk.index[msk])]
 f=a.groupby('pid').agg(count=('site','size'),peak=('nancy','max'),active=('nancy',lambda z:z.ge(2).sum()),ileum=('ileal','max'))
 assert len(f)==385
 f=f[f.active>0]
 assert len(f)==193 and f.active.ge(2).sum()==60
 ext=pd.concat([f.active.ge(2).rename('multiple'),f[['count','ileum']],pd.get_dummies(f.peak,drop_first=True),cov.loc[f.index].iloc[:,:3]],axis=1).astype(float)
 for k in B:
  onefit(B.loc[f.index,k],ext,family='extent',study='MSCCR',program=k,outcome='Blood',multiple=int(f.active.ge(2).sum()))
 saved['extent']=(ext,B.loc[f.index])
def arraytest(gl):
 d,x=pd.read_pickle(tmp/'cd.pkl')
 v=d[d.active.notna()].copy()
 bl=d[d.tissue=='blood'].copy()
 assert not bl.duplicated(['who','week']).any()
 j=v.merge(bl,on=['who','week'],validate='m:1')
 for a in ['m_Sex','age']:assert j[a+'_x'].eq(j[a+'_y']).all()
 assert j.m_treatment_group_y.str.replace('PBO','Placebo').eq(j.m_treatment_group_x).all()
 key=['who','week','site']
 v=v[v.groupby(key).active.transform('nunique')==1]
 A=x.loc[v.index].groupby([v[k] for k in key]).mean()
 B=x.loc[bl.index].set_axis(pd.MultiIndex.from_frame(bl[key[:2]]))
 j=A.index.droplevel(2).isin(B.index)
 A=A.loc[j]
 B=B[B.index.isin(A.index.droplevel(2))]
 ref=[a.index[a.index.get_level_values('week')==0] for a in [A,B]]
 g=getgenes([A.loc[ref[0]],B.loc[ref[1]]],'GSE100833',gl)
 A=score(A,ref[0],g);B=score(B,ref[1],g)
 active=v.groupby(key).active.first().loc[A.index]
 for t in [0,6,22]:
  a=A.xs(t,level='week')
  b=B.xs(t,level='week')
  injury=active.xs(t,level='week')
  if t:
   anchor=A.xs(0,level='week')
   ix=a.index.intersection(anchor.index)
   a=a.loc[ix]-anchor.loc[ix]
   injury=injury.loc[ix]-active.xs(0,level='week').loc[ix]
   b=b.loc[ix.unique(level='who')]-B.xs(0,level='week').loc[ix.unique(level='who')]
  gut=a.groupby(level=0).mean()
  cov=pd.DataFrame(index=gut.index)
  cov['n']=a.groupby(level=0).size()
  cov['ileum']=pd.Series(a.index.get_level_values('site')=='Terminal Ileum',index=a.index).groupby(level=0).mean()
  meta=bl[bl.week==t].set_index('who').loc[gut.index]
  assert meta.m_Sex.isin(['F','M']).all()
  cov['age']=meta.age.astype(float)
  cov['female']=meta.m_Sex.eq('F').astype(float)
  if t:
   cov['first_ust']=meta.arm.eq('Ust').astype(float)
   if t==22:cov['second_ust']=meta.m_treatment_group.str.endswith('_Ust').astype(float)
  print('CD week',t,len(gut),len(a),flush=True)
  paired('GSE100833 '+('baseline' if not t else f'change to week {t}'),gut,b.loc[gut.index],injury.groupby(level=0).mean(),cov,'external_')
 return g
def serum(t,X,gl,raw):
 proteins=t.columns[t.columns.get_loc('4E-BP1'):t.columns.get_loc('uPA')+1]
 ok=t[proteins].notna().any(axis=1)
 v=t.loc[ok]
 assert v.groupby('visit_key')[proteins].nunique().max().max()==1
 v=v[v.visit==v.groupby('pid').visit.transform('min')]
 assert v.groupby('pid').visit_key.nunique().max()==1 and v.pid.nunique()==156
 cols=['uc','female','Berlin','age']
 pr=v.groupby('pid')[list(proteins)+cols].first()
 gut=X.loc[v.index].groupby([v.pid,v.site]).mean().groupby(level=0).mean()
 h=v.groupby(['pid','site'])[['injury','ileal']].mean().groupby(level=0).mean()
 cov=pr[cols].join(h.ileal).astype(float)
 aliases={'IL8':'CXCL8','EN-RAGE':'S100A12','MMP-1':'MMP1','MMP-10':'MMP10','IFN-gamma':'IFNG','MCP-1':'CCL2','MCP-2':'CCL8','MCP-3':'CCL7','MCP-4':'CCL13','uPA':'PLAU','PD-L1':'CD274','TNFB':'LTA','TRAIL':'TNFSF10','IL-1 alpha':'IL1A','IL-10RA':'IL10RA','IL-10RB':'IL10RB','IL-12B':'IL12B','IL-17A':'IL17A','IL-17C':'IL17C','IL-18R1':'IL18R1','IL-20':'IL20','IL-20RA':'IL20RA','IL-22 RA1':'IL22RA1','IL-24':'IL24','IL-2RB':'IL2RB','IL-4':'IL4','CSF-1':'CSF1','OPG':'TNFRSF11B','TRANCE':'TNFSF11','SCF':'KITLG','4E-BP1':'EIF4EBP1','LAP TGF-beta-1':'TGFB1','TWEAK':'TNFSF12','LIF-R':'LIFR','TGF-alpha':'TGFA','Flt3L':'FLT3LG','Beta-NGF':'NGF','FGF-19':'FGF19','FGF-21':'FGF21','FGF-23':'FGF23','NT-3':'NTF3'}
 for p in proteins:
  symbol=aliases.get(p,p)
  for k,l in gl.items():
   if symbol not in l:continue
   ix=pr[p].dropna().index
   if len(ix)<50 or pr.loc[ix,p].nunique()<2:continue
   adjacent=[v for v in l if v!=symbol]
   loo=norm(raw[adjacent],t.index).mean(axis=1).loc[v.index].groupby([v.pid,v.site]).mean().groupby(level=0).mean()
   for label,C in [('Base',cov),('Activity',cov.join(zr(h.injury)))]:
    onefit(zr(pr.loc[ix,p]),pd.concat([zr(gut.loc[ix,k]),C.loc[ix]],axis=1),family='serum',study='IBDome',program=k,outcome=label,protein=p,symbol=symbol)
    onefit(zr(pr.loc[ix,p]),pd.concat([zr(loo.loc[ix]),C.loc[ix]],axis=1),family='serum_omitting_target',study='IBDome',program=k,outcome=label,protein=p,symbol=symbol)
 saved['serum']=(gut,pr,h,cov,aliases)
def main():
 t,x,m,y,b=pd.read_pickle(tmp/'bulk.pkl')
 ref=m.groupby('pid').nancy.transform('count').eq(0)
 base=[x.index,m.index[ref],b.index[b.index.isin(m.loc[ref,'pid'])]]
 g=getgenes([a.loc[j] for a,j in zip([x,y,b],base)],'IBDome and MSCCR')
 X,Y,B=[score(a,j,g)for a,j in zip([x,y,b],base)]
 within('IBDome',t,X)
 msccr(m,Y,B)
 serum(t,X,g,x)
 cross=arraytest(g)
 matched=score(y,base[1],cross)
 bp=score(b,base[2],cross)
 gut,blood,dose,cov=saved['MSCCR']
 d=m[m.nancy.notna()]
 a=matched.loc[d.index].groupby([d.pid,d.site]).mean().groupby(level=0).mean().loc[gut.index]
 XP=pd.concat([zr(dose.rename('severity')),cov],axis=1)
 for k in a:
  onefit(zr(a[k])-zr(bp.loc[gut.index,k]),XP,family='identical_genes',study='MSCCR',program=k,outcome='Gut minus blood')

 r=pd.DataFrame(rows)
 r['coordination']=r.program.map(markers.coordination)
 assert np.isfinite(r[['beta','lo','hi','p']]).all().all()
 r['q']=r.groupby('family').p.transform(lambda x:stats.false_discovery_control(x))
 write(pd.DataFrame(cover),'coverage')
 write(r,'estimates')
 pd.to_pickle(saved,tmp/'scores.pkl')
 print(r.groupby('family').agg(tests=('p','size'),BH=('q',lambda v:(v<.05).sum())))
if __name__=='__main__':main()
