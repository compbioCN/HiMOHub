"""Conditional organ contrasts in study case and control strata. Output includes only aggregate ranks."""
from ava import *
import itertools
from scipy.stats import rankdata,false_discovery_control
md=md.query("reference_class in ['case','control']").copy()
# Restrict both groups to the same recorded sampling site within each source.
by={}
assert len(valid)==85 and valid.sum()==82
for key,idx in md.groupby(['o','block','tissue27','reference_class','donor','lineage']).groups.items():
 z=expr[idx][:,valid];n=md.loc[idx,'count'].values
 if n.sum()<10:continue
 d=np.sum(np.isfinite(z)*n[:,None],axis=0)
 score=np.nansum(z,axis=0)/np.maximum(1,d)
 score[d<10]=np.nan
 by.setdefault(key[:3],{}).setdefault(key[3],{}).setdefault(key[4],{})[key[5]]=score
src={}
for (o,b,s),data in by.items():
 if set(data)!={'case','control'}:continue
 assert not set(data['case'])&set(data['control'])
 cov=[]
 for a in ['control','case']:
  u=[np.stack([v[l] for l in groups])for v in data[a].values() if len(v)==3]
  if len(u)<5:break
  v=np.stack(u)
  ok=np.isfinite(v).all(1)&(v[:,0]+v[:,1]>0)&(v[:,1]+v[:,2]>0)
  keep=ok.sum(0)>=max(5,.75*len(u))
  av=np.where(ok[:,None,:],v,0).sum(0)/np.maximum(ok.sum(0),1)
  av[:,~keep]=np.nan
  cov.append((len(u),av))
 if len(cov)<2:continue
 n1,n2=[x[0] for x in cov]
 scores=np.stack([x[1]for x in cov])
 scores[:,:,~np.isfinite(scores).all((0,1))]=np.nan
 if np.isfinite(scores[0,0]).sum()<10:continue
 order=(min(n1,n2),n1+n2,s)
 if b not in src or src[b][0]<order:src[b]=[order,o,s,n1,n2,scores]
g=pd.DataFrame([[b,*a[1:5],np.isfinite(a[5][0,0]).sum()]for b,a in src.items()],columns=['source','organ','site','controls','cases','common'])
print(g)
g.to_csv(D/'Strata.tsv',sep='\t',index=False)
# An organ needs two sources for a within-organ comparison.
v=g.groupby('organ').source.nunique();eligible=v.index[v>=2]
sel=g.loc[g.organ.isin(eligible)].reset_index(drop=True)
assert set(eligible)=={'Gut','Lung'}
reg=sel.organ.values;N=len(sel)
nms=pd.read_table(R/'cellular_landscape/landscape/catalog.tsv').set_index('signature').loc[f.family].short.to_numpy()[valid]
rows=[]
for a in sel.source:
 for j in np.flatnonzero(np.isfinite(src[a][5][0,0])):
  rows.append([a,nms[j],*src[a][5][:,:,j].ravel()])
pd.DataFrame(rows,columns='source program control_E control_M control_T case_E case_M case_T'.split()).to_csv(D/'Scores.tsv',sep='\t',index=False)
pairs=[]
for i,j in itertools.combinations(range(N),2):
 x,y=[src[sel.source.iloc[t]][5] for t in [i,j]]
 k=np.isfinite(x[0,0]+y[0,0])
 def rk(x):
  z=rankdata(x[:,:,k],axis=2)
  z-=z.mean(axis=2,keepdims=True)
  return z/np.linalg.norm(z,axis=2,keepdims=True)
 pairs.append((i,j,reg[i] if reg[i]==reg[j] else 'Across',int(k.sum()),np.einsum('ikl,jkl->ijk',rk(x),rk(y))))
assert min(p[3] for p in pairs)>=10
def calc(bits):
 a={}
 for i,j,k,_,r in pairs:
  a.setdefault(k,[]).append([r[bits[i],bits[j]],r[1-bits[i],1-bits[j]]])
 b={k:np.mean(z,0) for k,z in a.items()}
 within=(b['Gut']+b['Lung'])/2
 return within,b['Across'],within-b['Across']
swaps=np.array([calc(p)[2] for p in itertools.product([0,1],repeat=N)])
M=np.array([[1,0,0],[0,1,0],[0,0,1],[1,-1,0],[1,0,-1],[0,-1,1]])
ch=(swaps[:,1]-swaps[:,0])@M.T
p=(abs(ch)>=abs(ch[0])-1e-12).mean(axis=0)
within,between,delta=calc(np.zeros(N,dtype=int))
r=pd.DataFrame(dict(measure=['E','M','T','E-M','E-T','T-M'],control_within=M@within[0],control_across=M@between[0],control_gap=M@delta[0],case_within=M@within[1],case_across=M@between[1],case_gap=M@delta[1],difference=ch[0],p=p,q=false_discovery_control(p)))
print(sel[['controls','cases']].sum(),len(pairs),min(p[3] for p in pairs),max(p[3] for p in pairs))
print(r.round(4).to_string(index=False));r.to_csv(D/'Organ_status.tsv',sep='\t',index=False)
