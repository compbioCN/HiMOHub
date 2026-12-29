"""Rebuild the release's cluster components from restricted high-confidence cellular landscape scores."""
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
R=D.parents[1]
meta,expr=pd.read_pickle(R/'cellular_landscape/core27/private/scores.pkl')
assert meta['count'].sum()==23031807
assert meta.loc[meta.modality.eq('cell'),'count'].sum()==18770949
assert np.array_equal(np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r'),np.load(R/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
f=pd.read_table(R/'program_families/atlas/families.tsv')
c=pd.read_table(R/'cellular_landscape/landscape/catalog.tsv').set_index('signature').loc[f.family]
valid=~f.sex_flag.to_numpy()
assert np.array_equal(f.genes,c.genes) and valid.sum()==82
names=c.short.to_numpy()[valid]
groups=['Epithelial','MonoMac','T']
meta['o']=meta.tissue27.replace(dict.fromkeys(['Intestine','Small bowel','Ileum','Colon','Rectum','Duodenum'],'Gut'))
u=pd.read_table(R/'cellular_landscape/design/public/clusters.tsv').set_index('cluster')
assert len(u)==258
u=u.loc[u.lineage.isin(groups),['lineage','name']]
dr=R/'figure_assembly/tissue'
ref=pd.read_table(dr/'direct_scores.tsv')
assert ref.source.nunique()==59 and len(ref)==4261
programs=pd.read_table(dr/'programs.tsv').set_index('short').loc[names,['name','theme']]
programs['genes']=c.genes.to_numpy()[valid]
roster=ref[['source','panel','tissue','donors']].drop_duplicates().reset_index(drop=True)
assert len(roster)==59
W=np.zeros((59,len(u),82))
C=np.zeros_like(W)
N=np.zeros_like(W,dtype=np.int32)
m=meta.loc[(meta.scale=='counts')&(meta.modality=='cell')&meta.lineage.isin(groups)&meta.block.isin(roster.source)]
assert meta.index.equals(pd.RangeIndex(len(meta)))
for i,(s,p,o,d) in enumerate(roster.itertuples(index=False,name=None)):
    matched=p=='Matched'
    t=m[(m.o==o)&(m.block==s)]
    if matched:
        t=t[t.role=='donor_count']
    dc=pd.factorize(t.donor)[0] if matched else np.zeros(len(t),int)
    cc=u.index.get_indexer(t.cluster)
    assert dc.min()>=0 and cc.min()>=0
    a=np.zeros((dc.max()+1,len(u),82));b=np.zeros_like(a)
    z=expr[t.index][:,valid]
    np.add.at(a,(dc,cc),np.nan_to_num(z))
    np.add.at(b,(dc,cc),np.isfinite(z)*t['count'].to_numpy()[:,None])
    J=[np.where(u.lineage==g)[0] for g in groups]
    n=np.stack([b[:,j].sum(1) for j in J])
    e,h,l=[a[:,j].sum(1)/np.maximum(y,1) for j,y in zip(J,n)]
    expected=ref.loc[ref.source.eq(s)].set_index('program').reindex(names)
    take=expected.E.notna().to_numpy()
    ok=(n.min(axis=0)>=(10 if matched else 100))&(e+h>0)&(l+h>0)&take
    if matched: np.testing.assert_array_equal(ok.sum(0)[take],expected.scored.to_numpy()[take])
    for idx,(j,y) in enumerate(zip(J,n)):
        inv=ok/np.maximum(y,1)/np.maximum(ok.sum(0),1)
        W[i,j]=np.einsum('dkp,dp->kp',b[:,j],inv)
        C[i,j]=np.einsum('dkp,dp->kp',a[:,j],inv)
        N[i,j]=np.einsum('dkp,dp->kp',b[:,j],ok)
        np.testing.assert_allclose(W[i,j].sum(0),take,atol=1e-11)
        np.testing.assert_allclose(C[i,j].sum(0)[take],expected['EMT'[idx]].to_numpy()[take],rtol=0,atol=1e-11)
# n is a count of profiles per source, cluster and program, never a patient count.
np.savez_compressed(D/'components.npz',W=W,C=C,N=N)
u.to_csv(D/'clusters.tsv',sep='\t')
programs.to_csv(D/'programs.tsv',sep='\t')
extra=pd.read_pickle(R/'cellular_landscape/core27/private/blocks.pkl')[0].drop_duplicates('block').set_index('block')
roster=roster.join(extra[['projects','in_NMF','in_previous']],on='source',validate='1:1')
assert roster.projects.notna().all() and not roster.loc[roster.panel=='Additional',['in_NMF','in_previous']].to_numpy().any()
ref[['panel','source','tissue','program','donors','scored']].to_csv(D/'eligibility.tsv',sep='\t',index=False)
roster.to_csv(D/'sources.tsv',sep='\t',index=False)
print('All 12,783 lineage means reproduced at absolute tolerance 1e-11.')
print(roster.groupby(['panel','tissue']).agg({'source':'size','donors':'sum'}))
