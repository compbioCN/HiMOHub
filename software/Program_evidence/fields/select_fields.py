"""Source coordinates for the two representative CosMx fields in Figure 7.

Run with the atlas archive and the RNA and protein linkage modules. For an
offline check of the selection, masks and counts, use check_maps.py instead.
"""
from pathlib import Path
import importlib.util
import pandas as pd
import numpy as np

OUT=Path(__file__).resolve().parent
HOME=OUT.parents[1]
ST=HOME/'donor_contrasts/spatial'
spec=importlib.util.spec_from_file_location('analysis_48', ST/'analyze.py')
an=importlib.util.module_from_spec(spec)
spec.loader.exec_module(an)
SK='GSE314158'
UC='GSE283625'
from check_maps import select, label, verify, OTHER
def save(t,name):
    t.to_csv(OUT/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')

def main():
    alloc=pd.read_table(ST/'allocation_specimens.tsv')
    alloc=alloc[alloc.test.eq('pair')&(alloc.project.eq(UC)|(alloc.project.eq(SK)&alloc.group_code.eq('LS')))].copy()
    counts=pd.read_table(ST/'gated_counts.tsv')
    counts=counts[counts.project.eq(UC)|(counts.project.eq(SK)&counts.group_code.eq('LS'))].copy()
    fovs=select(alloc,counts)
    save(alloc,'specimens')
    save(counts,'fields')
    manifest=pd.read_table(HOME/'source_registry/tables/manifest.tsv')
    files={Path(t.path).name:t.path for t in manifest.itertuples() if t.projects in ['GEO/'+p for p in [SK,UC]]}
    protein=pd.read_table(an.IF/'cells.tsv.gz').merge(pd.read_table(an.IF/'fields.tsv')[['id','filename']].drop_duplicates(),on='id',how='left',validate='m:1')
    src=pd.read_table(an.IF/'sources.tsv')
    results=[]
    meta=[]
    for p,id in fovs.items():
        q=src[src.project.eq(p)].iloc[0]
        assert len(src[src.project.eq(p)])==1
        df,_=an.joint(p,protein[protein.project.eq(p)],src,files)
        m=df[df.depth.ge(10)&df.id.eq(id)].copy()
        assert len(m)>=50 and m.fov.nunique()==1 and m.record.nunique()==1
        assert m.shape[0]==pd.read_table(ST/'field_linkage.tsv').set_index('id').loc[id,'used']
        pos=['x_slide_mm','y_slide_mm'] if p==UC else ['CenterX_global_px','CenterY_global_px']
        metadata=pd.read_csv(files[q.filename],usecols=['fov',q.x,q.y,'Area.um2','Mean.PanCK',*pos])
        raw=metadata[metadata.fov==m.fov.iloc[0]].rename(columns={q.x:'x_px',q.y:'y_px'})
        m=m.merge(raw,on=['x_px','y_px','fov'],how='left',validate='1:1',suffixes=('','_source'))
        assert m['Mean.PanCK'].eq(m['Mean.PanCK_source']).all()
        lens=np.sqrt(m['Area.um2']/m['Area'])
        um=float(lens.median())
        assert np.max(np.abs(lens-um))<1e-9
        # Verify the two coordinate systems share the same geometry.
        for axis,ori,key in zip(['x_px','y_px'],[1,-1],pos):
            slide=m[key]*(1e3 if p==UC else um)
            assert np.ptp(slide-ori*m[axis]*um)<.02
        m['x_um']=m.x_px*um
        m['y_um']=m.y_px*um
        m=m.rename(columns={'Mean.CD45':'CD45','Mean.PanCK':'PanCK','Area.um2':'area_um2','Area':'area_px2'})
        m['pair']=m['S100A8']+m['S100A9']
        m['other']=m[OTHER].sum(axis=1)
        m['gate']=label(m)
        keep=['project','record','group_code','fov','id','cell','x_px','y_px','x_um','y_um','gate','CD45','PanCK','S100A8','S100A9','pair','other','depth','area_um2','area_px2',*OTHER]
        m=m[keep].sort_values('cell')
        for col in ['x_px','y_px','S100A8','S100A9','pair','other','depth','area_px2',*OTHER]:
            assert m[col].eq(m[col].astype(int)).all()
            m[col]=m[col].astype(int)
        results.append(m)
        sample=alloc.loc[alloc.project.eq(p)]
        rec=sample[sample.record.eq(m.record.iloc[0])].iloc[0]
        f=m.groupby('gate')[['pair','other']].sum()
        a,b=f.loc['PanCK']
        c,d=f.loc['CD45']
        meta.append(dict(project=p,record=rec.record,group_code=rec.group_code,fov=m.fov.iloc[0],id=id,cells=len(m),
                         um_per_px=um,raw_x=q.x,raw_y=q.y,PanCK_median=m.PanCK.median(),CD45_median=m.CD45.median(),
                         individuals=len(sample),median_log2_OR=sample.log2odds.median(),individual_OR=2**rec.log2odds,
                         PanCK_cells=m.gate.eq('PanCK').sum(),CD45_cells=m.gate.eq('CD45').sum(),
                         PanCK_pair=a,PanCK_other=b,CD45_pair=c,CD45_other=d,field_OR=(a*d)/(b*c),url=q.url,sha256=q.sha256))
    save(pd.concat(results,ignore_index=True),'cells')
    save(pd.DataFrame(meta),'selected')
    verify(OUT)
if __name__=='__main__':main()
