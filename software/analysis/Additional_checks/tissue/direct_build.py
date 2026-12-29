"""Direct E, M, T profile audit. Uses cellular landscape filtered count caches.
Run with python direct_build.py PROJECT_ROOT after extract.py.
Only aggregate means and donor counts are exported. E, M and T are direct
program scores in epithelial, monocyte/macrophage and T cells. Matched
sources average across eligible donor codes. Additional sources pool cells.
The denominator shared by lineages is not used in any score tested. The original
eligibility mask is preserved to hold donors and programs fixed across analyses.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd


O=Path(__file__).resolve().parent
R=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else O.parents[1]
P=R/'cellular_landscape/core27/private'
sel=np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r')
assert len(sel)==23031807 and np.array_equal(sel,np.load(R/'program_discovery/discovery/population/archive_row.npy',mmap_mode='r'))
f=pd.read_table(R/'program_families/atlas/families.tsv')
c=pd.read_table(R/'cellular_landscape/landscape/catalog.tsv').set_index('signature').loc[f.family]
keep=~f.sex_flag.to_numpy()
assert np.array_equal(f.genes,c.genes) and keep.sum()==82
names=c.short.to_numpy()[keep]
organs=['Gut','Lung','Skin']
lineages=['Epithelial','MonoMac','T']
ref=pd.read_table(O/'allocation.tsv')
assert ref.source.nunique()==59 and len(ref)==4261
def extract(panel):
    matched=panel=='Matched'
    ids=ref[ref.panel==panel]
    h,a,b=pd.read_pickle(P/('donors.pkl' if matched else 'blocks.pkl'))
    threshold=10 if matched else 100
    mask=h.organ.isin(organs)&h.lineage.isin(lineages)&h.block.isin(ids.source)&h['count'].ge(threshold)
    keys=['organ','block']+(['donor'] if matched else [])
    z=h.loc[mask,keys+['lineage']].copy()
    z['row']=z.index
    idx=z.pivot(index=keys,columns='lineage',values='row')[lineages].dropna().astype(int)
    profiles={};tissues={}
    for (organ,source),g in idx.groupby(level=[0,1]):
        expected=ids.loc[ids.source.eq(source)].set_index('program').reindex(names)
        assert source not in profiles and set(expected.tissue.dropna())=={organ}
        ij=g.to_numpy()
        n=b[ij][:,:,keep]
        x=a[ij][:,:,keep]/np.maximum(n,1)
        e,m,t=x.transpose(1,0,2)
        ok=(n.min(axis=1)>=threshold)&(e+m>0)&(t+m>0)
        take=ok.sum(axis=0)>=(max(5,np.ceil(.75*len(g))) if matched else 1)
        assert np.array_equal(take,expected.E.notna())
        if matched:
            assert set(expected.donors.dropna())=={len(g)}
            np.testing.assert_array_equal(ok.sum(axis=0)[take],expected.scored.to_numpy()[take])
        # Verify exactly the original units. These ratios are not used in the test.
        for target,other in ((expected.E,e),(expected['T'],t)):
            tmp=np.divide(other,other+m,out=np.full_like(other,np.nan),where=ok)
            np.testing.assert_allclose(np.nanmean(tmp[:,take],axis=0),target.to_numpy()[take],atol=8e-13,rtol=0)
        direct=np.full((3,len(names)),np.nan)
        direct[:,take]=np.nanmean(np.where(ok[:,None,:],x,np.nan)[:,:,take],axis=0)
        profiles[source]=direct
        tissues[source]=organ
    assert set(profiles)==set(ids.source)
    return profiles,tissues


if __name__=='__main__':
    rows=[]
    for panel in ('Matched','Additional'):
        profiles,tissues=extract(panel)
        for src,x in profiles.items():
            for j in np.flatnonzero(np.isfinite(x).all(axis=0)):
                rows.append([panel,src,tissues[src],names[j],*x[:,j]])
    keys=['panel','source','tissue','program']
    out=pd.DataFrame(rows,columns=keys+['E','M','T'])
    out=out.merge(ref[keys+['donors','scored']],on=keys,validate='1:1')
    assert len(out)==len(ref)==4261
    out.to_csv(O/'direct_scores.tsv',index=False,sep='\t',float_format='%.17g')
    print(out.groupby('panel').agg(sources=('source','nunique'),source_programs=('program','size')))
