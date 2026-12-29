"""Use public spatial measurements. No atlas row reads. Unit is donor or source specimen."""
from pathlib import Path
import numpy as np,pandas as pd,itertools
from scipy.spatial import cKDTree
from scipy.stats import ttest_1samp,t,false_discovery_control
from scipy.sparse import csr_matrix
out=Path(__file__).resolve().parent
root=out.parents[1];D=root/'regulatory_evidence/spatial'
prox={'Myeloid':'LST1 CSF1R TYROBP AIF1 FCER1G','Epithelial':'KRT8 KRT18 KRT19 EPCAM KRT14 KRT5','Fibroblast':'DCN COL1A1 COL1A2 PDGFRA','Endothelial':'VWF PECAM1 CDH5 CLDN5','T cell':'TRAC CD3D CD3E CD2','B cell':'CD79A MS4A1 CD19 BANK1'}
g=pd.read_table(D/'GridGenes.tsv');gene={k:v.split() for k,v in prox.items()}
for key in ['IFN','S100']:gene[key]=[s for s in g.loc[g.program==key,'gene']if s not in set(sum(gene.values(),[]))]
pd.DataFrame([(k,i)for k,v in gene.items()for i in v],columns=['score','gene']).to_csv(out/'genes.tsv',index=False,sep='\t')
def save(x,f): x.to_csv(out/(f+'.tsv'),index=False,sep='\t',float_format='%.10g')
def one(p):
 d=dict(np.load(p));xy=np.c_[d['col'],d['row']*np.sqrt(3)]*.5;n=len(xy)
 E=cKDTree(xy).query_pairs(4.001,output_type='ndarray');r=np.linalg.norm(xy[E[:,0]]-xy[E[:,1]],axis=1)
 Z=pd.DataFrame(np.log2(1+d['counts']*(1e4/d['umi'][:,None])),columns=d['genes']).dropna(axis=1)
 def score(v):
  cols=[x for x in v if x in Z]
  return Z[cols].mean(axis=1).values if len(cols)>=.8*len(v) else np.full(n,np.nan)
 x=np.array([score(v) for v in gene.values()]).T
 dx=np.c_[np.ones(n),np.log(d['umi']),np.log(d['det'])]
 # Keep type markers in the outcome. Residualize the program against all available same-spot markers.
 ctrl=np.c_[dx,x[:,:6][:,np.isfinite(x[:,:6]).all(0)]]
 xm=x[:,:6]-dx@np.linalg.pinv(dx)@np.nan_to_num(x[:,:6])
 xp=x[:,6:]-ctrl@np.linalg.pinv(ctrl)@np.nan_to_num(x[:,6:])
 Y=np.c_[xm,xp]
 ds=[]
 for mask in [r<=1.01,(r>3.01)&(r<=4.01)]:
  if mask.sum()<20:return []
  a,b=E[mask].T;w=np.bincount(E[mask].ravel(),minlength=n);V=Y-(w@Y)/w.sum()
  sd=np.sqrt(w@np.square(V)/w.sum());V/=np.where(sd>1e-8,sd,np.nan)
  A=csr_matrix((np.ones(len(a)),(a,b)),shape=(n,n));A+=A.T
  ds.append(((A@V[:,:6]).T@V[:,6:])/w.sum())
 return [[*(str(d[k])for k in ('study','src','group','donor','sec')),n,cell,program,ds[0][a,b],ds[1][a,b]]for a,cell in enumerate(prox)for b,program in enumerate(['IFN','S100'])]
def tests(x,by,value='gap',mn=5):
 rows=[]
 for keys,u in x.groupby(by):
  v=u[value].dropna().values;n=len(v)
  if n<mn:continue
  est=v.mean();ci=t.ppf(.975,n-1)*v.std(ddof=1)/np.sqrt(n);p=ttest_1samp(v,0).pvalue
  rows.append([*keys,n,est,est-ci,est+ci,p])
 R=pd.DataFrame(rows,columns=by+['n','mean','lo','hi','p'])
 if len(R):R['q']=false_discovery_control(R.p)
 return R
s=pd.DataFrame([z for f in sorted((D/'intermediate').glob('*.npz'))for z in one(f)],columns=['study','src','group','unit','sec','spots','lineage','program','near','far'])
s['gap']=s.near-s.far
a=s.groupby(['study','src','unit','group','lineage','program'],as_index=False)[['near','far','gap']].mean()
assert not a.duplicated(['src','unit','lineage','program','group']).any()
a['tissue']=a.src.replace({'Skin I':'Skin','Skin II':'Skin'})
save(a,'units');b=a.query('group in ["lesion","disease"]').copy()
assert b[['src','unit']].drop_duplicates().shape[0]==57
save(tests(b,['tissue','lineage','program']),'sites')
z=b.pivot(index=['tissue','src','unit','lineage'],columns='program',values='gap').dropna().reset_index()
z['delta']=z.S100-z.IFN
save(tests(z,['tissue','lineage'],'delta'),'differential')
u=a.loc[a.tissue=='Skin'].pivot(index=['study','unit','lineage','program'],columns='group',values='gap').dropna(subset=['lesion','reference']).reset_index()
u['change']=u.lesion-u.reference
save(tests(u,['lineage','program'],'change'),'skin_pairs')
save(tests(u,['study','lineage','program'],'change'),'skin_sources')
# A separate IF analysis asks whether CD45-high surroundings show distinct partner and PanCK intensities.
p=pd.read_table(root/'assay_comparisons/spatial/if_specimen.tsv')
q=p.melt(id_vars=['project','unit','marker','group'],value_vars=['neighbor_partner','neighbor_PanCK'],value_name='diff')
q['target']=np.where(q.variable=='neighbor_partner',q.marker,'PanCK')
q['project']=q.project.str.split('/').str[-1]
m=q.groupby(['project','unit','target'],as_index=False)['diff'].mean()
save(tests(m,['project','target'],'diff'),'protein')
v=q.loc[q.project=='GSE314158'].pivot(index=['unit','target'],columns='group',values='diff').dropna().reset_index()
v['delta']=v.LS-v.NL;assert len(v)==14
save(tests(v,['target'],'delta'),'protein_pairs')
for f in ('sites','differential','skin_pairs','protein','protein_pairs'):
 y=pd.read_table(out/(f+'.tsv'));print(f,len(y));print(y.sort_values('p').round(5).head(6).to_string(index=False))
# Explicit omnibus test across the 5 study-defined tissue sets. Welch-Satterthwaite approximation.
from scipy.stats import f as fdist
res=[]
for (cell,program),y in b.groupby(['lineage','program']):
 gs=[i.gap.dropna().to_numpy()for _,i in y.groupby('tissue')]
 k=len(gs);n=np.array(list(map(len,gs)));assert min(n)>=4 and k==5
 m=np.array([h.mean()for h in gs]);w=n/np.array([np.var(h,ddof=1)for h in gs])
 mu=np.average(m,weights=w);a1=np.sum((1-w/w.sum())**2/(n-1))
 F=np.sum(w*(m-mu)**2)/(k-1)/(1+2*(k-2)*a1/(k*k-1));df=(k*k-1)/(3*a1)
 res.append([cell,program,n.sum(),F,k-1,df,fdist.sf(F,k-1,df)])
jj=pd.DataFrame(res,columns=['cell','program','n','F','df1','df2','p']);jj['q']=false_discovery_control(jj.p)
save(jj,'across_sites');print(jj.sort_values('p').head())
print('QC',s.sec.nunique(),s.drop_duplicates(['src','sec']).spots.sum())
