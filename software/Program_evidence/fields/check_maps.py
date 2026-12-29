"""Recompute exemplar choices, gating and counts from the accompanying source tables."""
from pathlib import Path
import pandas as pd
import numpy as np
OTHER=['CD14','CD36','CXCL8','CYP1B1','IL1R2','INHBA','LYZ','THBS1','VCAN']
def select(alloc,counts):
    ans={}
    for p,g in alloc.groupby('project',sort=False):
        dist=abs(g.log2odds-g.log2odds.median())
        record=g[dist<=dist.min()+1e-9].record.min()
        f=counts[counts.project.eq(p)&counts.record.eq(record)]
        a=f.groupby('id').cells.min()
        ans[p]=a[a.eq(a.max())].index.min()
    return ans

def label(m):
    raw=m[['CD45','PanCK']].to_numpy()
    z=np.log1p(raw)
    z=(z-z.mean(axis=0))/z.std(axis=0)
    hi=z>np.median(z,axis=0)
    lo=z<np.median(z,axis=0)
    return np.select([hi[:,1]&lo[:,0],hi[:,0]&lo[:,1]],['PanCK','CD45'],default='Other')

def verify(folder):
    load=lambda f:pd.read_table(folder/(f+'.tsv'))
    alloc=load('specimens')
    counts=load('fields')
    m=load('cells')
    meta=load('selected')
    for row in alloc.itertuples():
        sub=counts[counts.project.eq(row.project)&counts.record.eq(row.record)&counts.group_code.eq(row.group_code)]
        hi=sub[sub.gate.str.startswith('PanCK')].set_index('id')
        lo=sub[sub.gate.str.startswith('CD45')].set_index('id')
        assert set(hi.index)==set(lo.index)
        total=hi.pair+hi.other+lo.pair+lo.other
        up=(hi.pair*lo.other/total).sum()
        down=(hi.other*lo.pair/total).sum()
        assert np.allclose([up,down,np.log2(up/down)],[row.num,row.den,row.log2odds],atol=1e-8,rtol=1e-8)
    selected=select(alloc,counts)
    assert set(m.id)==set(meta.id)==set(selected.values())
    assert m['pair'].eq(m.S100A8+m.S100A9).all()
    assert m.other.eq(m[OTHER].sum(axis=1)).all()
    assert m.depth.ge(10).all() and not m.duplicated(['id','cell']).any()
    for i in meta.itertuples():
        t=m[m.id.eq(i.id)]
        assert i.id==selected[i.project]
        assert t.gate.eq(label(t)).all()
        assert np.allclose(t.area_um2/t.area_px2,i.um_per_px**2)
        assert np.allclose(t.x_um,t.x_px*i.um_per_px) and np.allclose(t.y_um,t.y_px*i.um_per_px)
        assert len(t)==i.cells and t[['project','record','fov']].drop_duplicates().shape[0]==1
        for k in ['PanCK','CD45']:
            a=t[t.gate.eq(k)]
            b=counts[counts.id.eq(i.id)&counts.gate.str.startswith(k)].iloc[0]
            assert len(a)==b.cells
            assert all(a[c].sum()==b[c] for c in ['S100A8','S100A9','pair','other'])
            assert len(a)==getattr(i,k+'_cells')
            assert all(a[c].sum()==getattr(i,k+'_'+c) for c in ['pair','other'])
        assert np.isclose(i.PanCK_pair*i.CD45_other/(i.PanCK_other*i.CD45_pair),i.field_OR)
        print(i.id,len(t),'cells,',i.um_per_px,'µm/px, OR',i.field_OR)
if __name__=='__main__':verify(Path(__file__).resolve().parent)
