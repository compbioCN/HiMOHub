"""Verify the figure analyses from study-level and assay-level aggregates."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from scipy.stats import rankdata,false_discovery_control,binomtest

if not __debug__:
    raise SystemExit("Checks require assertions. Run without the -O option.")

D=Path(__file__).resolve().parent
def tab(name):return pd.read_table(D/'cross_tissue'/(name+'.tsv'))
def BH(p):return false_discovery_control(np.asarray(p))
def compare(a,b):
    np.testing.assert_allclose(a,b,atol=1e-13,rtol=1e-6,equal_nan=True)
def extract(d):
 d=d[d.gene.notna()].copy()
 d=d[d.gene.str.match(r'^[A-Za-z0-9.-]+$')].copy()
 # Directional conjunction over sources and disease families. Remove one source or disease
 # at a time, Bonferroni-test for any signal among remaining hypotheses, retain worst P.
 # Includes every assay and shared-control comparison in multiplicity correction.
 records=[]
 for g,y in d.groupby('gene'):
  ns=y.study.nunique()
  nf=y.family.nunique()
  if min(ns,nf)<2:continue
  p=np.where(y.effect>0, y.p/2, 1-y.p/2)
  p=np.vstack([p,np.where(y.effect<0,y.p/2,1-y.p/2)])
  pr=np.zeros(2)
  for col in [y.study.to_numpy(),y.family.to_numpy()]:
   for code in set(col):
    k=col!=code
    pr=np.maximum(pr,(p[:,k].min(axis=1)*k.sum()).clip(max=1))
  records.append((g,len(y),ns,nf,pr[0],pr[1],min(1,2*min(pr)),1 if pr[0]<pr[1] else -1 if pr[0]>pr[1] else 0))
 r=pd.DataFrame(records,columns=['gene','tests','sources','families','up_p','down_p','p','sign'])
 if len(r):r['q']=BH(r.p)
 return r.sort_values('p')

m=tab('skinprotein/shared_tissue').set_index('gene')
assert len(m)==498 and m.both.sum()==15
criteria=m.skin_in_S2 & (m.skin_reported_T_LH<.05) & ((m.skin_fc>=1.5)|(m.skin_fc<=1/1.5))
assert np.array_equal(criteria & m.gut_author_hit & ((m.skin_fc-1)*(m.gut_fc-1)>0),m.both)
x=tab('skinprotein/rna_by_block').pivot(index='gene',columns='block_id',values='effect')
x=x.dropna()
x=x.loc[x.ne(0).all(axis=1)]
assert x.shape==(250,16)
p=x.gt(0).sum(axis=1).apply(lambda v:binomtest(v,n=16).pvalue)
compare(p,m.loc[x.index,'sign_p'])
compare(BH(p),m.loc[x.index,'sign_q'])
key=tab('skinprotein/panel_b_key').drop_duplicates('block_id')
widths=key.column.str.split().str[0].value_counts().to_dict()
assert widths=={'Skin':10,'Gut':6}
display=pd.read_table(D/'source_tables/fig8/panel_b.tsv',index_col=0)
order=key.set_index('column').loc[display.columns,'block_id']
assert order.str.len().min()>0
cols=tab('skinprotein/rna_by_block').pivot(index='gene',columns='block_id',values='effect')
compare(cols.loc[display.index,order],display)
print('Tissue proteins, RNA sign tests and heatmap key verified.')
m=tab('gutprotein/rna_protein')
rng=np.random.default_rng(3709)
con=[]
for program,g in m.dropna(subset=['ratio']).groupby('program'):
 for study in ['IBDome','MSCCR']:
  r=rankdata(g.ratio);x=rankdata(g[study+'_estimate']);n=len(g)
  r-=(n+1)/2;x-=(n+1)/2
  observed=(x*r).sum()
  rho=observed/np.linalg.norm(r)/np.linalg.norm(x)
  hits=0
  for _ in range(20):
   z=rng.permuted(np.tile(x,(10000,1)),axis=1)
   hits+=(abs(z@r)>=abs(observed)-1e-10).sum()
  con.append(dict(program=program,study=study,people=int(g[study+'_people'].min()),genes=n,rho=rho,p=(1+hits)/200001))
t=pd.DataFrame(con)
t['q']=false_discovery_control(t.p)

compare(t[['rho','p','q']],tab('gutprotein/concordance')[['rho','p','q']])
z=tab('protein/paired')
c=tab('protein/paired_contrasts')
assert len(z)==138 and len(c)==16
compare(BH(z.p),z.q_all)
compare(BH(c.p_boot),c.q_boot)
for adj in [True,False]:
    a=z[(z.injury_adjusted==adj)&(z.dx=='Both')]
    cc=c[c.injury_adjusted==adj].difference.to_numpy()
    for i,k in enumerate(['CXCL9','CXCL10','CXCL11','S100A12','CXCL8']):
        b=a[a.feature==k].set_index('test').beta
        compare(2*b['Same target']-b.sum(),cc[i])
    compare(cc[5:],[cc[:5].mean(),cc[:3].mean(),cc[3:5].mean()])
print('Four permutation tests and both families of serum comparisons verified.')
for kind,src,dest,key,n,mx in [('Protein','protein_input','subjects','gene',1242,8),
                               ('Metabolite','metabolite_input','metabolites','matched_label',184,14)]:
    raw=tab('protein/'+src).rename(columns={key:'gene'})
    expected=tab('protein/'+dest).set_index(key).sort_index()
    replay=extract(raw).set_index('gene').sort_index()
    assert replay.index.equals(expected.index) and len(replay)==n and sum(replay.q<.05)==mx
    for col in ['tests','sources','families','p','sign','q']:
        compare(replay[col],expected[col])
    print(kind,n,'directional tests verified.')
for name in ['jointprotein/programs','spatial/sites','spatial/skin_pairs','spatial/across_sites','metabolism/tissue_associations','metabolism/direct_contrasts']:
    v=tab(name)
    compare(BH(v.p),v.q)
f=tab('spatial/IF_ranks')
for _,x in f.groupby('distance'):compare(BH(x.p),x.q)
assert tab('regulation/coloc_candidates').query("strict_support==1").gene.nunique()==7
print('Lung, spatial and metabolic adjustments and colocalization gene count verified.')
