from extract import genes
from read import *
from scipy import stats
from sklearn.linear_model import Ridge
names=['Marker','Lineages','Programs']
def z(x):return (x-x.mean())/x.std(ddof=0)
def run():
 t,x,m,y,u=pd.read_pickle(P/'inputs.pkl')
 ref=m.groupby('pid').nancy.transform('count').eq(0)
 assert set(m.loc[ref,'pid']).isdisjoint(m.loc[~ref,'pid'])
 print('Reference and test',m.loc[ref,'pid'].nunique(),m.loc[~ref,'pid'].nunique())
 y0=y.loc[ref]; T=z(x);Y=((y-y0.mean())/y0.std(ddof=0))
 ub=u.loc[u.index.isin(m.loc[ref,'pid'])]
 b=((u-ub.mean())/ub.std(ddof=0)).mean(axis=1)
 b/=b.loc[ub.index].std(ddof=0)
 m['Blood']=m.pid.map(b)
 m['CRP']=m.crp_jjmgl_log2.astype(float)
 m['Calprotectin']=m.log2_fecalcalpro_mgperg.astype(float)
 vfeat=pd.read_table(V/'core27/public/Source27_bulk_genes.tsv')
 cg=set.union(*[set.intersection(*[set(s.split('|'))for s in vfeat.loc[vfeat.panel.eq(k),'genes']])for k in ['Epithelial','Myeloid']])
 w=1/t.groupby('pid').pid.transform('size')
 print('Training N',len(t),t.pid.nunique(),t.groupby('dx').pid.nunique())
 print('Cal N',m.loc[ref].shape,ub.shape)
 coeff=[];cov=[];allout={};roster=[]
 for ver in ['Full','Common']:
  gl=genes(); A=pd.DataFrame(index=t.index); B=pd.DataFrame(index=m.index)
  keep=[]
  for k,gs in gl.items():
   avail=[s for s in gs if s in Y and np.isfinite(Y[s]).all() and np.isfinite(T[s]).all() and (ver=='Full' or len(gs)!=28 or s in cg)]
   assert len(avail)>=min(10,max(2,len(gs)-1))
   print(ver,k,len(avail),set(gs)-set(avail))
   keep+=avail
   cov.append([ver,k,len(gs),len(avail),'|'.join(avail),'|'.join(sorted(set(gs)-set(avail)))or '-'])
   A[k]=T[avail].mean(axis=1);B[k]=Y[avail].mean(axis=1)
  A=z(A); B=(B-B.loc[ref].mean())/B.loc[ref].std(ddof=0)
  assert np.isfinite(B).all().all() and np.isfinite(A).all().all()
  scores=m.copy()
  for lab,n in zip(names,[1,5,7]):
   a=A.iloc[:,:n];bb=B.iloc[:,:n]
   fit=Ridge(alpha=1,solver='cholesky').fit(a,t.injury,sample_weight=w.to_numpy())
   for f,v in zip(['Intercept',*a.columns],[fit.intercept_,*fit.coef_]):coeff.append([ver,lab,f,v])
   scores[lab]=fit.predict(bb)
  assert scores.Marker.corr(B.S100)>0.9999
  allout[ver]=(scores.loc[~ref],A,B)
 save(pd.DataFrame(cov,columns='version panel specified measured genes omitted'.split()),'genes')
 save(pd.DataFrame(coeff,columns='version model variable beta'.split()),'weights')
 for stage,g in [('IBDome biopsies',t),('MSCCR reference',m.loc[ref]),('MSCCR evaluation',m[~ref&m.nancy.notna()])]:
  for dx,r in g.groupby('dx'):
   roster.append([stage,dx,r.pid.nunique(),len(r),r.ileal.sum(),(r.ileal==0).sum()])
 save(pd.DataFrame(roster,columns='stage disease people samples ileal nonileal'.split()),'cohorts')
 pd.to_pickle(allout,P/'models.pkl')
if __name__=='__main__':run()
