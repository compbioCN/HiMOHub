"""Extension to the original six-nearest-cell analysis using reference ranks 19–24.
Only aggregated tables and one map without specimen identifiers are released.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import ttest_1samp,t,false_discovery_control
D=Path(__file__).resolve().parent;R=D.parents[1]
def save(x,title):
    x.to_csv(D/(title+'.tsv'),sep='\t',index=False,float_format='%.12g')
def compute():
    info=pd.read_table(R/'assay_comparisons/spatial/if_fov.tsv.gz')
    files=pd.read_table(R/'source_registry/tables/manifest.tsv').set_index('file_id')
    info=info[info.project.isin(['GEO/GSE234713','GEO/GSE283625','GEO/GSE314158'])].copy()
    assert not info.duplicated(['file_id','fov']).any() and len(info)==542 and info.n.sum()==879319
    # Select the most populated psoriatic lesion field irrespective of marker contrasts.
    example=info.query('project=="GEO/GSE314158" and group=="LS"').nlargest(1,'n').iloc[0]
    fields=[]
    for file,subset in info.groupby('file_id'):
        p=files.loc[file].path
        cols=pd.read_csv(p,nrows=0).columns
        x,y=('x_FOV_px','y_FOV_px') if 'x_FOV_px' in cols else ('CenterX_local_px','CenterY_local_px')
        marker=subset.marker.iloc[0]
        names=['Mean.CD45','Mean.'+marker,'Mean.PanCK']
        raw=pd.read_csv(p,usecols=[x,y,'Area','fov']+names,float_precision='round_trip')
        raw=raw[(raw.Area>0)&(raw[names].min(axis=1)>=0)&np.isfinite(raw).all(axis=1)]
        by=raw.groupby('fov')
        for u in subset.itertuples():
            rr=by.get_group(u.fov)
            xy=rr[[x,y]].values
            Z=np.log2(1+rr[names].values)
            assert len(rr)==u.n and u.n>=50 and np.min(np.std(Z,axis=0))>1e-8
            tree=cKDTree(xy)
            # Preserve original six-neighbor tie resolution. Additional ranks use a 25-neighbor query.
            def neighbors(k):
                nb=tree.query(xy,k=k+1)[1]
                return np.stack([z[z!=h][:k] for h,z in enumerate(nb)])
            nearest=neighbors(6)
            far=neighbors(24)[:,18:24]
            assert not np.any((nearest[:,:,None]==far[:,None,:]))
            anchor=Z[:,0]
            low,high=np.quantile(anchor,[.25,.75])
            assert high>low
            def delta(nb):
                return Z[nb[anchor>=high],1:].mean((0,1))-Z[nb[anchor<=low],1:].mean((0,1))
            one=delta(nearest);ref=delta(far)
            np.testing.assert_allclose(one,[u.neighbor_partner,u.neighbor_PanCK],atol=1e-10,rtol=0)
            fields.extend([[u.project.split('/')[-1],u.unit,u.group,u.fov,m,u.n,f,r,f-r] for m,f,r in zip([marker,'PanCK'],one,ref)])
            if u.file_id==example.file_id and u.fov==example.fov:
                demo=pd.DataFrame(np.c_[xy,Z],columns=['x','y','CD45','CD68','PanCK'])
                demo['field']=u.fov
                save(demo,'IF_map')
    df=pd.DataFrame(fields,columns='project unit group fov target cells near far delta'.split())
    u=df.groupby(['project','unit','group','target'],as_index=False)[['near','far','delta']].mean()
    n=df.groupby(['project','unit','group','target'],as_index=False).agg(fovs=('fov','size'),cells=('cells','sum'))
    u=u.merge(n,validate='one_to_one')
    k=pd.MultiIndex.from_frame(u[['project','unit']])
    u['record']=pd.factorize(k,sort=True)[0]+1
    u=u.drop(columns='unit')
    save(u,'IF_specimens')
    return u
def summarize(df):
    a=df.groupby(['project','record','target'],as_index=False)[['near','far','delta']].mean()
    def est(y):
        h=t.ppf(.975,len(y)-1)*y.std(ddof=1)/len(y)**.5
        return len(y),y.mean(),y.mean()-h,y.mean()+h,ttest_1samp(y,0).pvalue
    rows=[]
    for (proj,tar),f in a.groupby(['project','target']):
        for name in ['near','far','delta']:
            rows.append([proj,tar,name,*est(f[name])])
    results=pd.DataFrame(rows,columns='project target distance n mean lo hi p'.split())
    results['q']=results.groupby('distance').p.transform(false_discovery_control)
    ref=pd.read_table(D/'protein.tsv').sort_values(['project','target'])
    cols=['n','mean','lo','hi','p','q']
    np.testing.assert_allclose(results.query('distance=="near"')[cols],ref[cols],atol=1e-8,rtol=1e-8)
    save(results,'IF_ranks')
    print(results.query('distance=="delta"').to_string(index=False))
if __name__=='__main__':
    summarize(compute())
