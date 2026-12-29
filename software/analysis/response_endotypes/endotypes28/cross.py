"""Transfer the bulk hierarchy into matched cell lineages from the fixed response endotype triad roster."""
from tree import *
from itertools import combinations
R0=D.parent/'modules28'
x,Z,genes=pd.read_pickle(R0/'private/data.pkl')
pair=pd.read_pickle(R0/'private/pairs.pkl')
roster=pd.read_table(R0/'public/Module28_roster.tsv')
f,br,rho,bc,L,M=pd.read_pickle(Q/'tree.pkl')
M0=R/'reference_atlas/release'
rows=np.load(M0/'analysis_rows.npy',mmap_mode='r')
assert len(rows)==23031807 and np.array_equal(rows,np.load(R/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
assert roster.block.is_unique
A=np.zeros((len(genes),len(f)))
for i,k in enumerate(f):
 for g in tx.U[k]:A[genes.index(g),i]=1
assert A.sum(1).max()==1
attenuate='--remove-early' in sys.argv
if attenuate:
 omit='FOS FOSB FOSL1 FOSL2 JUN JUNB JUND EGR1 EGR2 EGR3 EGR4 NR4A1 NR4A2 NR4A3 ATF3'.split()
 A[np.isin(genes,omit),:]=0
W=np.isfinite(Z)@A
mean=(np.nan_to_num(Z)@A)/np.maximum(1,W)
mean[W<np.maximum(4,2*A.sum(0)/3)]=np.nan
support=((Z>0)@A)/np.maximum(1,W)
allrows=[]
for a in roster.itertuples():
 if a.fold not in ('Discovery','Held out'):continue
 q=pair[(pair.project==a.project)&(pair.tissue==a.tissue)&pair[a.partner].gt(0)]
 assert len(q)==a.n and q.donor.is_unique
 vec=[];labels=['T','MonoMac',a.partner]
 for lineage in labels:
  h=x[x.lineage==lineage].reset_index().set_index('uid').loc[q.uid]
  assert h.block.eq(a.block).all() and h.donor.is_unique and h.donor.tolist()==q.donor.tolist()
  ii=h['index'].to_numpy()
  X=pd.get_dummies(h[['reference_class','diagnosis_code','treatment']],dtype=float,drop_first=True).values
  X=np.c_[np.ones(len(h)),X,np.log(h.n/h.total),np.log(h.mapped/h.n)]
  assert len(h)-np.linalg.matrix_rank(X)>=3
  B=st.rankdata(mean[ii],axis=0)
  B=B-X@(np.linalg.pinv(X)@B)
  n=np.linalg.norm(B,axis=0)
  good=(n>1e-7)&(support[ii].mean(0)>=.10)
  B[:,good]/=n[good]
  B[:,~good]=np.nan
  vec.append(B)
 CM=[]
 for u,v in combinations(range(3),2):
  C=vec[u].T@vec[v]
  CM.append(means([C,C.T]))
 same=means([v.T@v for v in vec]);other=means(CM)
 for b,ix in br.items():
  for mode,J in [('Within',same),('Between',other)]:
   N,r,outside,diff=branch_stats(J,ix)
   allrows.append([a.fold,a.project,a.block,a.tissue,a.partner,a.n,a.profiles,mode,b,N,r,outside,diff])
t=pd.DataFrame(allrows,columns='split project source tissue partner n profiles mode branch pairs rho background difference'.split())
out(t,'reduced_lineages' if attenuate else 'lineages')
rows=[]
for (split,mode,branch),v in t.groupby(['split','mode','branch']):
 for var in ['rho','difference']:
  good=v[v[var].notna()]
  rows.append([split,mode,branch,var,good.n.sum(),*tests(good[var])])
z0=pd.DataFrame(rows,columns='split mode branch measure n studies rho lo hi p'.split())
z0['q']=bh(z0.p);out(z0,'reduced_summary' if attenuate else 'cell_summary')
print(z0[z0['mode']=='Between'].round(4).to_string(index=False))

if not attenuate:
 comparison=[]
 for mode in ['Within','Between']:
  for split in ['Discovery','Held out']:
   z=t.loc[(t['mode']==mode)&(t.split==split)]
   a=z.pivot(index='source',columns='branch',values='difference')
   for b,c in combinations(a.columns,2):
    comparison.append([mode,split,b,c,*tests(a[b]-a[c])])
 comp=pd.DataFrame(comparison,columns='mode split first second studies difference lo hi p'.split())
 comp['q']=bh(comp.p);out(comp,'cell_pairs')
