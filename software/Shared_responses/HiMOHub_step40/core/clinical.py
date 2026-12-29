"""Clinical associations for the four cross-lineage contrasts, with joint and relative scores."""
from inputs import *
import statsmodels.api as sm
from scipy.linalg import qr
contrasts=pd.read_table(O/'contrasts.tsv')
w=contrasts.query("metric=='bias' and q<0.05 and r>0").groupby(['first','second']).size()
selected=list(w[w==2].index);assert len(selected)==4
for i,j in selected:assert not set(sc.G[i])&set(sc.G[j])
def z(x):return (x-x.mean())/x.std(ddof=0)
def coordinates(x,y):
 x=z(x);y=z(y)
 return pd.DataFrame({'bias':z(x-y),'intensity':z(x+y)})
def model(y,d,b=None,group=None,weight=None):
 X=d.copy()
 if b is not None:X=pd.concat([X,b],axis=1)
 if group is None:X=sm.add_constant(X,has_constant='add')
 assert X.index.equals(y.index) and np.isfinite(X).all().all() and np.linalg.matrix_rank(X.values)==X.shape[1]
 if group is not None:
  fit=sm.WLS(y,X,weights=weight).fit(cov_type='cluster',cov_kwds={'groups':group},use_t=True)
 else:fit=sm.OLS(y,X).fit(cov_type='HC3',use_t=True)
 return [[k,fit.params[k],*fit.conf_int().loc[k],fit.pvalues[k]]for k in d]
def clinical():
 x,s,g,m=pd.read_pickle(B/'private/data.pkl')
 e=pd.read_pickle(B/'private/endpoints.pkl')
 info=pd.read_table(B/'public/Gradient28_clinical.tsv')
 out=[];cover=[]
 for (p,v),d in e.items():
  clinical=info[info.project.eq(p)].endpoint.unique()
  k=0 if (len(clinical)==1 or v!='response') else 1
  y=z(d.endpoint.rank())
  for i,j in selected:
   act=[]
   for a in [i,j]:
    genes=[t for t in sc.G[a]if t in g[p]]
    assert len(genes)>=max(4,len(sc.G[a])*2/3)
    cover.append([p,a,names[a],'|'.join(genes)])
    act.append(g[p].loc[d.index,genes].mean(1))
   u=coordinates(*act)
   for result in model(y,u):
    out.append([p,x[x.project.eq(p)].diagnosis.item(),clinical[k],len(d),names[i],names[j],*result])
 save(pd.DataFrame(cover,columns='project signature program used'.split()).drop_duplicates(),'clinical_panels')
 h=pd.DataFrame(out,columns='project disease endpoint n first second metric beta low high p'.split());h['q']=bh(h.p)
 save(h,'clinical_bulk')
 print(h[h.q<.05].round(4).to_string(index=False))
def regional(b):
 rows=[]
 for study in ['MSCCR','IBDome']:
  d=b[study+'_regional'];n=d.pid.nunique();nv=d.visit_key.nunique()
  def delta(x):return x-x.groupby(d.visit_key).transform('mean')
  Z=delta(pd.get_dummies(d.site,dtype=float))
  U=Z.iloc[:,qr(Z.to_numpy(),pivoting=True,mode='economic')[2][:np.linalg.matrix_rank(Z)]]
  w=1/d.groupby('visit_key').site.transform('size')/d.groupby('pid').visit_key.transform('nunique')
  assert np.allclose(w.groupby(d.pid).sum(),1)
  for i,j in selected:
   x=coordinates(d[names[i]],d[names[j]])
   for r in model(delta(d.injury),delta(x),U,d.pid,w):
    rows.append([study,n,nv,len(d),names[i],names[j],*r])
 h=pd.DataFrame(rows,columns='study people visits samples first second metric beta low high p'.split());h['q']=bh(h.p);save(h,'regional_injury')
 print(h.round(5).to_string(index=False))
def paired(b):
 rows=[]
 for study in ['MSCCR','GSE100833 baseline','GSE100833 change to week 6','GSE100833 change to week 22']:
  gut,blood,dose,cov=b[study]
  for i,j in selected:
   a,c=[coordinates(t[names[i]],t[names[j]]) for t in [gut,blood]]
   # Concurrent gut to blood correspondence conditional on clinical or histological burden and the other coordinate.
   for label in a:
    r=model(c[label],a,cov.join(z(dose).rename('injury')))[list(a).index(label)]
    rows.append([study,len(a),names[i],names[j],*r])
 h=pd.DataFrame(rows,columns='study n first second metric beta low high p'.split());h['q']=bh(h.p);save(h,'paired_blood')
 print(h[(h.q<.05)|(h.study=='MSCCR')].round(5).to_string(index=False))
if __name__=='__main__':
 b=pd.read_pickle(D.parent/'blood/private/scores.pkl')
 clinical(); regional(b); paired(b)
