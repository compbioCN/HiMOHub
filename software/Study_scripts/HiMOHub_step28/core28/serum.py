"""Exploratory paired profile contrasts. Keep clinical test set unchanged."""
from bridge import *
from itertools import combinations
def rank(x):
 a=st.rankdata(x,axis=1);return (a-a.mean(axis=1,keepdims=True))/a.std(axis=1,keepdims=True)
t,m,X,Y,blood=pd.read_pickle(P/'bridge.pkl')
d=m.dropna(subset='nancy').join(Y)
pid=d.groupby('pid').first()
tissue=d[order].groupby(d.pid).mean()
ix=pid.index.intersection(blood.index)
assert len(ix)==472
rows=[];rng=np.random.default_rng(28201)
for what in ['Overall','Adjusted']:
 A=tissue.loc[ix].values;C=blood.loc[ix].values
 if what=='Adjusted':
  l=d.groupby('pid').agg(n=('site','size'),ileal=('ileal','mean'),nancy=('nancy','max')).loc[ix]
  l['uc']=(pid.loc[ix].dx=='UC')*1
  l['age']=pd.to_numeric(pid.loc[ix].study_eligibility_age_at_endo)
  l['sex']=(pid.loc[ix].demographics_gender=='Female')*1
  print(pid.loc[ix].demographics_gender.value_counts().to_dict(),l.isna().sum().sum())
  a=np.c_[np.ones(len(l)),l]
  assert np.linalg.matrix_rank(a)==a.shape[1]
  A=A-a@np.linalg.lstsq(a,A,rcond=None)[0];C=C-a@np.linalg.lstsq(a,C,rcond=None)[0]
 rr=[]
 for h in range(50):
  pick=rng.integers(len(ix),size=(100,len(ix)))
  if not h:pick[0]=np.arange(len(ix))
  rr.append((rank(A[pick])*rank(C[pick])).mean(1))
 rr=np.concatenate(rr)
 for a,b in combinations(range(6),2):
  x=rr[:,b]-rr[:,a]
  rows.append([what,order[b],order[a],len(ix),rr[0,b],rr[0,a],x[0],*np.quantile(x[1:],[.025,.975]),min(1,2*(1+min((x[1:]<=0).sum(),(x[1:]>=0).sum()))/len(x))])
e=pd.DataFrame(rows,columns='model first second n r_first r_second difference lo hi p_boot'.split())
e['q_boot']=st.false_discovery_control(e.p_boot)
output(e,'bloodtests')
print(e[e['first']=='IFN response'].round(4).to_string(index=False))
# IBDome. One row per enrolled person, earliest biopsy visit with a proteome.
pro=list(t.columns[t.columns.get_loc('4E-BP1'):t.columns.get_loc('uPA')+1])
u=t[t[pro].notna().any(axis=1)].join(X)
assert u.groupby('visit_key')[pro].nunique().max().max()==1
u=u[u.groupby('pid').visit.transform('min')==u.visit]
u=u.groupby('pid').agg({**{k:'mean' for k in order+['injury','ileal']},**{k:'first'for k in pro+['uc','age','female','Berlin']}})
v=[]
for p in pro:
 for i in order:
  keep=u[[i,p,'injury','ileal','uc','age','female','Berlin']].dropna()
  if len(keep)<50:continue
  a=keep.rank()
  a=(a-a.mean())/a.std()
  a=a.loc[:,a.notna().all()]
  if p not in a:continue
  y=a.pop(p)
  fit=sm.OLS(y,sm.add_constant(a)).fit(cov_type='HC3',use_t=True)
  v.append([p,i,len(y),fit.params[i],*fit.conf_int().loc[i],fit.pvalues[i]])
h=pd.DataFrame(v,columns='protein axis people beta lo hi p'.split())
h['q']=st.false_discovery_control(h.p)
output(h,'protein')
print(h.nsmallest(8,'q').round(5));print(h.query('q < .05').groupby('axis').size())
