"""Use measured grid coordinates for a representative psoriasis section. Verify all source counts."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import ttest_1samp, false_discovery_control, wilcoxon
D=Path(__file__).resolve().parent
R=D.parents[1]
def save(df,n):df.to_csv(D/(n+'.tsv'),sep='\t',index=False,float_format='%.12g')
def prepare():
    F=R/'regulatory_evidence/spatial/intermediate'
    meta=[]
    for p in sorted(F.glob('*.npz')):
        z=dict(np.load(p))
        meta.append([p.name,*[str(z[k]) for k in ['study','group','src','dx','donor']],len(z['row'])])
        xy=np.c_[z['col'],z['row']*np.sqrt(3)]*.5
        edges=cKDTree(xy).query_pairs(4.001,output_type='ndarray')
        dist=np.linalg.norm(xy[edges[:,0]]-xy[edges[:,1]],axis=1)
        assert len(xy)>=20 and dist.min()>.99 and (dist<=1.01).sum()>=20 and (dist>3.01).sum()>=20
    scope=pd.DataFrame(meta,columns='p study group src disease unit spots'.split())
    assert len(scope)==126 and scope.spots.sum()==120687
    sick=scope[scope.group.isin(['disease','lesion'])]
    assert len(sick)==77 and len(sick[['src','unit']].drop_duplicates())==57
    print('Disease sections and spots',len(sick),sick.spots.sum())
    save(scope.groupby(['study','group','src','disease'],as_index=False).agg(sections=('p','size'),spots=('spots','sum'),units=('unit','nunique')),'RNA_scope')
    # Geometry-based illustration without optimizing effect size.
    chosen=sick.query('disease=="PSO"').nlargest(1,'spots').iloc[0]
    z=dict(np.load(F/chosen.p))
    xy=np.c_[z['col'],z['row']*np.sqrt(3)]*.5
    X=pd.DataFrame(np.log2(1+z['counts']*(1e4/z['umi'][:,None])),columns=z['genes']).dropna(axis=1)
    book=pd.read_table(D/'genes.tsv')
    assert book.gene.is_unique
    def score(s):
        names=list(set(s).intersection(X))
        names.sort()
        assert len(names)>=.8*len(s)
        return X[names].mean(axis=1).values
    by={k:score(v.gene) for k,v in book.groupby('score',sort=False)}
    y=np.stack([by[k] for k in ['IFN','S100']],axis=1)
    t=np.stack([by[k] for k in ['Myeloid','Epithelial','Fibroblast','Endothelial','T cell','B cell']],axis=1)
    depth=np.c_[np.ones(len(xy)),np.log(z['umi']),np.log(z['det'])]
    design=np.c_[depth,t]
    residual=y-design@np.linalg.pinv(design)@y
    myeloid=t[:,0]-depth@np.linalg.pinv(depth)@t[:,0]
    edges=cKDTree(xy).query_pairs(4.001,output_type='ndarray')
    d=np.linalg.norm(xy[edges[:,0]]-xy[edges[:,1]],axis=1)
    nn=edges[d<=1.01]
    w=np.bincount(nn.ravel(),minlength=len(xy))
    neighbor=np.bincount(nn.ravel(),weights=myeloid[nn[:,::-1]].ravel(),minlength=len(xy))/np.where(w>0,w,np.nan)
    Xout=pd.DataFrame(np.c_[xy,neighbor,residual],columns=['x','y','myeloid_neighbors','IFN','S100'])
    Xout['study']=chosen.study
    print('Illustration',chosen.study,len(xy),xy.max(0)-xy.min(0))
    save(Xout,'RNA_map')
def verify():
    uu=pd.read_table(D/'units.tsv')
    b=uu.query('group in ["disease","lesion"]')
    checks=pd.read_table(D/'sites.tsv')
    for key,v in b.groupby(['tissue','lineage','program']):
        ref=checks.set_index(['tissue','lineage','program']).loc[key]
        np.testing.assert_allclose(ttest_1samp(v.gap.dropna(),0).pvalue,ref.p,atol=1e-8)
    cells=[]
    for (organ,cell,pr),f in b.groupby(['tissue','lineage','program']):
        f=f.dropna(subset=['near','far'])
        cells.append([organ,cell,pr,len(f),f.near.mean(),f.far.mean(),(f.near-f.far).mean(),wilcoxon(f.gap,method='exact').pvalue])
    a=pd.DataFrame(cells,columns='tissue lineage program n near far gap signed_p'.split())
    a['signed_q']=false_discovery_control(a.signed_p)
    save(a,'RNA_distance')
    print(a[a.signed_q<.05])
    p=pd.read_table(D/'IF_specimens.tsv')
    rr=p.groupby(['project','target','record'],as_index=False).delta.mean()
    w=rr.groupby(['project','target']).delta.apply(lambda v:wilcoxon(v,method='exact').pvalue).reset_index(name='signed_p')
    w['signed_q']=false_discovery_control(w.signed_p)
    save(w,'IF_signed_rank')
    print(w)
if __name__=='__main__':
    prepare();verify()
