"""Follow-up comparison of blood and gut module transport. Independent of MSCCR, previously analysed series."""
from bridge import *
from scipy.sparse import load_npz
C=B/'program_discovery/discovery'
sel=np.load(B/'reference_atlas/release/analysis_rows.npy',mmap_mode='r')
assert len(sel)==23031807 and np.array_equal(sel,np.load(C/'population/archive_row.npy',mmap_mode='r'))
catalog=pd.read_table(O/'Transfer28_matchedgenes.tsv')
targets=sum(catalog.genes.str.split('|').tolist(),[])
m=pd.read_table(C/'units.tsv.gz',dtype={'dx':str,'donor':str})
sel=m[m.p.str.startswith('0e5c75')&(m.dx=='02.01')&(m.dn>=20)&(m.depth>=10000)]
def sc(site,c):
 h=C/'counts'/('0e5c75_'+site)
 tb=sel[(sel.p==h.name)&(sel.cluster==c)].set_index('donor')
 assert tb.index.is_unique
 x=load_npz(h.with_suffix('.npz'))[tb.id.to_numpy()]
 names=pd.read_table(B/'reference_atlas/core/genes.tsv').gene.values[np.load(h.with_suffix('.genes.npy'))]
 assert (x.sum(1).A1==tb.depth).all()
 ix=pd.Index(names).get_indexer(targets)
 return np.log2(1+1e6*pd.DataFrame(x[:,ix[ix>=0]].toarray(),columns=np.array(targets)[ix>=0],index=tb.index).div(tb.depth,axis=0))
def array():
 d=pd.read_pickle(old/'holdout/data/cd.pkl')[-1].copy()
 am=pd.read_table(B/'study_harmonization/bulk/array_map.tsv.gz',dtype=str)
 ref=am[(am.platform=='GPL13158')&am.symbol.isin(targets)].set_index('feature').symbol
 with gzip.open(files('100833')[0],'rt') as stream:
  for l in stream:
   if l.startswith('!series_matrix_table_begin'):break
  x=pd.read_table(stream,index_col=0,comment='!')
 x=x.groupby(ref).median().T.loc[d.index]
 for wk,l in d.groupby('week'):
  bio=l[l.active.notna()];bl=l[l.tissue=='blood']
  bb=x.loc[bl.index].set_axis(bl.who)
  yy=x.loc[bio.index].groupby([bio.who,bio.site]).mean().groupby(level=0).mean()
  j=bio.merge(bl,on='who',validate='m:1')
  for h in ['m_age','m_Sex']:assert j[h+'_x'].eq(j[h+'_y']).all()
  assert j.m_treatment_group_y.str.replace('PBO','Placebo').eq(j.m_treatment_group_x).all()
  yield f'Crohn W{wk}',bb,yy
def z(a):return (a-a.mean())/a.std(ddof=0)
def run():
 vv=[];genes=[]
 pairs=list(array())+[('IBDverse '+k,sc('blood',k),sc('ileum',k))for k in ['Total','T','MonoMac']]
 rng=np.random.default_rng(1010)
 for tag,bl,bi in pairs:
  j=bl.index.intersection(bi.index)
  print(tag,len(j))
  y,t=[z(x.loc[j])for x in (bl,bi)]
  avail=set(y.dropna(axis=1)).intersection(t.dropna(axis=1))
  s={}
  for f in catalog.itertuples():
   g=sorted(set(f.genes.split('|'))&avail)
   yes=len(g)>=max(4,2*f.target/3)
   genes.append([tag,f.axis,f.program,len(g),yes,'|'.join(g)])
   if yes:s[f.program]=np.stack([z(x[g].mean(axis=1)) for x in (y,t)],axis=1)
  profiles={}
  for k,l in catalog.groupby('axis'):
   ok=[p for p in l.program if p in s]
   if len(ok)>=len(l)*.5:profiles[k]=np.mean([s[p] for p in ok],axis=0)
  ix=rng.integers(len(j),size=(4999,len(j)));ix=np.vstack([np.arange(len(j)),ix])
  rr={}
  for k,w in profiles.items():
   a=st.rankdata(w[ix],axis=1);a-=a.mean(axis=1,keepdims=True);a/=a.std(axis=1,keepdims=True);r=a.prod(2).mean(1)
   rr[k]=r
  if {'IFN response','Early stress'}<=set(rr):rr['IFN minus stress']=rr['IFN response']-rr['Early stress']
  for k,r in rr.items():
   v=r[1:];vv.append([tag,k,len(j),r[0],*np.quantile(v,[.025,.975]),min(1,2*(1+min((v<=0).sum(),(v>=0).sum()))/len(r))])
 r=pd.DataFrame(vv,columns='context axis people estimate lo hi p_boot'.split());r['q_boot']=st.false_discovery_control(r.p_boot)
 output(pd.DataFrame(genes,columns='context axis program n eligible genes'.split()),'repeatgenes');output(r,'repeat')
 print(r[r.axis.isin(['IFN response','Early stress','IFN minus stress'])].round(4).to_string(index=False))
if __name__=='__main__':run()
