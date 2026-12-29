from prepare import *
import itertools
from scipy import stats
x,Z,genes=pd.read_pickle(P/'data.pkl')
pairs=pd.read_pickle(P/'pairs.pkl')
groups=read(O/'Module28_eligible.tsv')
assert set(read(A/'catalog.tsv').block)==set(read(A/'membership.tsv').block)
masks={'UTY','USP9Y','ZFY','TTTY14','TBL1Y','RPS4Y1','DDX3Y','XIST','PRKY','TXLNGY','TSIX','NLGN4Y','KDM5D','EIF1AY','TTTY10','LINC00278'}
fam=read(A/'families.tsv')
G={r.family:[g for g in r.genes.split('|') if g not in masks] for r in fam.itertuples() if not r.sex_flag}
G={k:v for k,v in G.items() if len(v)>=6}
panels=[(k,a,v[a::3]) for k,v in G.items() for a in range(3)]
def data(G=G,idx=None):
 gs=[(k,a,v[a::3]) for k,v in G.items() for a in range(3)]
 A=np.zeros((len(genes),len(gs)))
 for j,(_,_,aa) in enumerate(gs):
  for v in aa:A[genes.index(v),j]=1.
 V=np.isfinite(Z)@A
 Y=(np.nan_to_num(Z)@A)/np.maximum(1,V)
 Y[V<.8*A.sum(0)]=np.nan
 C=((Z>0)@A)/np.maximum(1,V)
 return Y,C
def get(I):
 a=pairs[pairs.project.eq(I.project)&pairs.tissue.eq(I.tissue)&pairs[I.partner].gt(0)].copy()
 assert len(a)==I.n and not a.donor.duplicated().any() and a.block.nunique()==1
 U=[x[x.lineage.eq(l)].set_index('uid',drop=False).loc[a.uid].copy() for l in ['T','MonoMac',I.partner]]
 h=[x[x.lineage.eq(l)].reset_index().set_index('uid').loc[a.uid,'index'].values for l in ['T','MonoMac',I.partner]]
 assert np.array_equal(x.uid.values[h[1]],a.uid)
 return U,h
def cov(y,base=False):
 X=pd.get_dummies(y[['reference_class','diagnosis_code','treatment']],dtype=float,drop_first=True).values
 if not base:X=np.c_[X,np.log(y.n/y.total),np.log(y.mapped/y.n)]
 return np.c_[np.ones(len(y)),X]
def resid(y,k):
 zz=stats.rankdata(y,axis=0)
 z=zz-k@(np.linalg.pinv(k)@zz)
 v=np.linalg.norm(z,axis=0)
 return z/np.maximum(1e-8,v),v>1e-6
def cross(z1,z2):
 return ((z1.sum(-1)*z2.sum(-1)).sum(0)-(z1*z2).sum((0,2)))/6
def compute(Y,C,g=G,base=False):
 out=[];vectors={};ids=[]
 for I in groups.itertuples():
  u,h=get(I);k=[cov(y,base) for y in u];df=min([len(t)-np.linalg.matrix_rank(t) for t in k])
  if df<3:continue
  key=dict(fold=I.fold,source=I.source,project=I.project,block=I.block,tissue=I.tissue,partner=I.partner,kind='Immune' if I.partner in ['B','NK'] else 'Structural',n=I.n,dimension=df,profiles=sum(y.n.sum() for y in u))
  if I.source=='GSE171213':key['fold']='Set aside'
  ids.append(key)
  ok=np.logical_and.reduce([np.isfinite(Y[ix]).all(0)&(C[ix].mean(0)>=.1) for ix in h])
  z=[]
  for ix,t in zip(h,k):
   r,a=resid(np.nan_to_num(Y[ix]),t);z.append(r.reshape(len(r),-1,3));ok&=a
  ok=ok.reshape(-1,3).all(1)
  edges=np.stack([cross(z[i],z[j]) for i,j in [(0,1),(0,2),(1,2)]],axis=1)
  for j in np.where(ok)[0]:
   p=list(g)[j];e=edges[j]
   out.append(dict(**key,code=p,program=c.loc[p,'short'],T_MonoMac=e[0],T_partner=e[1],MonoMac_partner=e[2],mean_r=e.mean()))
   vectors[I.project,I.tissue,I.partner,p]=np.stack([a[:,j,:] for a in z])
 return pd.DataFrame(out),pd.DataFrame(ids),vectors
def bh(a):return stats.false_discovery_control(np.asarray(a)) if len(a) else []
def calc(y):
 z=np.asarray(y);m=z.mean();s=stats.sem(z);w=stats.t.ppf(.975,len(z)-1)*s
 return m,m-w,m+w,2*stats.t.sf(abs(m)/s,len(z)-1)
def meta(d,blocklist='All',minimum=4):
 result=[]
 for p,a in d.groupby('code'):
  assert not a.block.duplicated().any()
  if len(a)<minimum:continue
  m,l,h,pv=calc(a.mean_r); ed=[calc(a[z]) for z in ['T_MonoMac','T_partner','MonoMac_partner']]
  pm=max(z[-1] for z in ed) if min(z[0] for z in ed)>0 else 1.
  result.append(dict(partition=blocklist,code=p,program=c.loc[p,'short'],sources=len(a),n=a.n.sum(),positive=(a.mean_r>0).sum(),T_MonoMac=ed[0][0],T_partner=ed[1][0],MonoMac_partner=ed[2][0],mean_r=m,lower=l,upper=h,p=pv,weakest_p=pm))
 b=pd.DataFrame(result)
 if len(b):
  b['q']=bh(b.p);b['weakest_q']=bh(b.weakest_p)
 return b
def select(x,d,how='All'):
 z=x.copy()
 if how!='All':z=z[z.kind==how]
 z=z.drop_duplicates('block')
 t=d.merge(z[['block','project','tissue','partner']],on=['block','project','tissue','partner'],validate='m:1')
 return z,t
def report(x,d):
 z,y=select(x,d)
 save(z,'roster');save(y,'study')
 print(z.groupby('fold').agg({'profiles':'sum','n':['sum','size']}))
 a=meta(y[y.fold=='Discovery'],'Discovery',5);b=meta(y[y.fold=='Held out'],'Held out',4)
 k=a[(a.q<.05)&(a.mean_r>0)].code
 v=b[b.code.isin(k)].copy()
 v['q']=bh(v.p);v['weakest_q']=bh(v.weakest_p)
 v['partition']='Validation'
 save(pd.concat([a,b,v]),'screen')
 print(a.sort_values('q')[['program','sources','n','mean_r','q','weakest_q']].to_string(index=False));print(v.sort_values('q').to_string(index=False))
 return z,y,a,v
if __name__=='__main__':
 save(pd.DataFrame([dict(code=p,program=c.loc[p,'short'],arm='ABC'[j],genes='|'.join(a)) for p,j,a in panels]),'arms')
 d,xx,vectors=compute(*data());save(d,'partners');pd.to_pickle((d,xx,vectors),P/'calc.pkl')
 z,y,a,v=report(xx,d)
