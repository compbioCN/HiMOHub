"""Repeat localization with each study's full set of measured program genes."""
import analyze as a
import check
import numpy as np
import pandas as pd
from scipy import spatial,stats

def full(m,genes,weights):
    n=len(m)
    p=m.project.iloc[0]
    xy=m[['x_px','y_px']].to_numpy()
    dist=spatial.cKDTree(xy).query(xy,k=7)[0][:,6]
    x,y=a.z(xy).T
    U=m[genes].to_numpy()
    depth=m.all_depth.to_numpy(float)
    log=np.log1p(1000*U/depth[:,None])
    P=a.z(np.log1p(m[['Mean.CD45','Mean.PanCK']].to_numpy()))
    design=np.column_stack([np.ones(n),a.z(np.column_stack([x,y,x*x,y*y,x*y,np.log1p(dist),np.log(depth),np.log1p(m.Area),np.log1p(m['Mean.DAPI'])]))])
    r=a.z(a.residual(log@weights,design)).T@a.z(a.residual(P[:,0]-P[:,1],design))/n
    values=[*r,r[1]-r[0],r[2]-r[3]]
    key=(p,m.id.iloc[0],m.record.iloc[0],m.group_code.iloc[0])
    stats=[(*key,n,pr,val) for pr,val in zip([a.A,a.B,a.C,a.D,a.E,a.F],values)]
    return stats,check.counts(key,P,U,genes,a.W[a.D])

def main():
    manifest=pd.read_table(a.ROOT/'source_registry/tables/manifest.tsv')
    files={a.Path(t.path).name:t.path for t in manifest.itertuples() if t.projects in ['GEO/'+p for p in a.STUDIES]}
    protein=pd.read_table(a.IF/'cells.tsv.gz').merge(pd.read_table(a.IF/'fields.tsv')[['id','filename']].drop_duplicates(),on='id',how='left',validate='m:1')
    src=pd.read_table(a.IF/'sources.tsv')
    rows=[]
    gates=[]
    symbols=[]
    for p,x in protein.groupby('project',sort=True):
        g=sorted((set(a.W[a.A])|set(a.W[a.B]))&a.panel[p])
        for j in [a.A,a.B]:
            for h in g:
                if h in a.W[j]:
                    symbols.append((p,j,h,a.W[j][h]))
        w=np.array([[d.get(gene,0) for d in a.W.values()] for gene in g])
        w=w/w.sum(0)
        df,_=a.joint(p,x,src,files,g)
        dep=df[df.depth>=10]
        used=dep[dep.groupby('id').id.transform('size')>=50]
        for _,m in used.groupby('id',sort=True):
            vals,ab=full(m,g,w)
            rows.extend(vals)
            gates.extend(ab)
    table=pd.DataFrame(rows,columns=['project','id','record','group_code','cells','program','r'])
    assert len(table)==541*6 and table.drop_duplicates('id').cells.sum()==847698 and table.r.notna().all()
    a.save(pd.DataFrame(symbols,columns=['project','program','gene','weight']),'panel_genes')
    a.save(table,'panel_fields')
    t=table.groupby(['project','program','record','group_code'],as_index=False).r.mean().groupby(['project','program','record'],as_index=False).r.mean()
    a.save(t,'panel_units')
    tab=t.groupby(['project','program']).r.apply(lambda x:a.infer(x.to_numpy())).unstack().reset_index()
    tab['q']=stats.false_discovery_control(tab.p)
    a.save(tab,'panel_summary')
    check.allocation(gates,a.save,a.infer,'panel_')
if __name__=='__main__':
    main()
