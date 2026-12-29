from pathlib import Path
import numpy as np, pandas as pd,itertools
from scipy.stats import rankdata,false_discovery_control
D=Path(__file__).resolve().parent
sel=pd.read_table(D/'Strata.tsv').query("organ!='Skin'").reset_index(drop=True)
N=len(sel)
reg=sel.organ.values
g=pd.read_table(D/'Scores.tsv',float_precision='round_trip')
src={}
for b in sel.source:
 q=g[g.source==b].set_index('program').reindex(g.program.unique())
 v=q[['control_E','control_M','control_T','case_E','case_M','case_T']].to_numpy().T.reshape(2,3,-1)
 src[b]=[None]*5+[v]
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
print(r.round(4).to_string(index=False));r.to_csv(D/'Recomputed.tsv',sep='\t',index=False)
