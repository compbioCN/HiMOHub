"""Generate all field and section summaries with linked unit IDs. Uses public spatial data only."""
from pathlib import Path
import importlib.util
import numpy as np
import pandas as pd
from scipy import sparse
D=Path(__file__).resolve().parent
ROOT=D.parents[1]
spec=importlib.util.spec_from_file_location('analysis_48',ROOT/'donor_contrasts/spatial/analyze.py')
an=importlib.util.module_from_spec(spec)
spec.loader.exec_module(an)
P=pd.read_excel(ROOT/'portal_figure/release/Submission/Source_Data/Fig4.xlsx',sheet_name='A program names')
P['cosmx']=['|'.join(sorted(set(t.split('|'))&an.common)) for t in P.genes]
P['common_n']=[len(set(t.split('|'))&an.common) for t in P.genes]
P['eligible']=P.common_n>=5
genes=sorted(set('|'.join(P[P.eligible].cosmx).split('|')))
print(P[['label','common_n','cosmx']].to_string(index=False),flush=True)
def save(df,name):
    df.to_csv(D/(name+'.tsv'),index=False,sep='\t',na_rep='NA')
def collect_cosmx():
    manifest=pd.read_table(ROOT/'source_registry/tables/manifest.tsv')
    files={Path(t.path).name:t.path for t in manifest.itertuples() if t.projects in ['GEO/'+p for p in an.STUDIES]}
    protein=pd.read_table(an.IF/'cells.tsv.gz').merge(pd.read_table(an.IF/'fields.tsv')[['id','filename']].drop_duplicates(),on='id',how='left',validate='m:1')
    src=pd.read_table(an.IF/'sources.tsv')
    rows=[]
    for p,a in protein.groupby('project',sort=True):
        df,n=an.joint(p,a,src,files,genes)
        dep=df[df.depth>=10]
        used=dep[dep.groupby('id').id.transform('size')>=50]
        for f,m in used.groupby('id'):
            x=an.z(np.log1p(m[['Mean.CD45','Mean.PanCK']].to_numpy()))
            hi=x>np.median(x,axis=0)
            lo=x<np.median(x,axis=0)
            for gate,z in [('immune',hi[:,0]&lo[:,1]),('epithelial',hi[:,1]&lo[:,0])]:
                d=dict(study=p,field=f,unit=m.record.iloc[0],group=m.group_code.iloc[0],gate=gate,profiles=z.sum(),depth=m.loc[z,'depth'].sum(),qc=len(m))
                d.update(m.loc[z,genes].sum().astype(int).to_dict())
                rows.append(d)
    x=pd.DataFrame(rows)
    prior=pd.read_table(ROOT/'donor_contrasts/spatial/gated_counts.tsv')
    for a,b in [('profiles','cells'),('S100A8','S100A8'),('S100A9','S100A9')]:
        assert np.array_equal(x[a].values,prior[b].values)
    assert len(x)==1082
    save(x,'cosmx')
def collect_visium(ref=False,strict=False):
    meta=pd.read_table(ROOT/'shared_response_figures/spatial/local/sections.tsv')
    meta=meta[meta.src.isin(['Duodenum','Gland','Intestine','Lung','Skin I','Skin II']) & meta.group.isin(['reference'] if ref else ['lesion','disease','external'])]
    e='KRT8 KRT18 KRT19 EPCAM KRT14 KRT5'.split()
    i='PTPRC LST1 CSF1R TYROBP AIF1 FCER1G TRAC CD79A MS4A1 CD19 BANK1'.split()
    e=sorted(set(e)-set(genes))
    i=sorted(set(i)-set(genes))
    rows=[];inventory=[]
    for m in meta.itertuples():
        folder=an.SP/m.key
        mp=np.load(folder/'map.npz')
        depth=mp['depth'].astype(float)
        g=list(np.load(folder/'genes.npy'))
        csc=sparse.csc_matrix(tuple(np.load(folder/(j+'.npy'),mmap_mode='r') for j in ['data','ind','ptr']),shape=(len(depth),len(g)))
        assert len(set(g))==len(g)
        common=[t for t in genes if t in g]
        eg=[t for t in e if t in g]
        ig=[t for t in i if t in g]
        inv=dict(study=m.study,field=m.key,src=m.src,tissue=m.tissue,dx=m.dx,unit=m.unit,unit_type=m.unit_type,group=m.group,spots=len(depth),E='|'.join(eg),I='|'.join(ig),missing_genes='|'.join(sorted(set(genes)-set(g))))
        def values(names):
            return csc[:,[g.index(h) for h in names]].toarray().astype(float)
        def score(names):
            return np.log1p(values(names)*1e4/np.maximum(depth[:,None],1)).mean(axis=1)
        diff=score(eg)-score(ig)
        ok=(depth>0) & np.isfinite(diff)
        hi,lo=np.quantile(diff[ok],[2/3,1/3])
        inv.update(high=hi,low=lo)
        a=ok & (diff>hi)
        b=ok & (diff<lo)
        if strict:
            a &= diff>0
            b &= diff<0
        inv.update(delta_E=float(score(eg)[a].mean()-score(eg)[b].mean()) if a.any() and b.any() else np.nan,delta_I=float(score(ig)[a].mean()-score(ig)[b].mean()) if a.any() and b.any() else np.nan)
        inv.update(epithelial=int(a.sum()),immune=int(b.sum()))
        inv['eligible']=min(a.sum(),b.sum())>=10 and min(len(eg),len(ig))>=3
        inventory.append(inv)
        if not inv['eligible']:continue
        z=values(common)
        for gate,ix in [('epithelial',a),('immune',b)]:
            d=dict(study=m.study,field=m.key,unit=m.unit,group=m.group,gate=gate,profiles=ix.sum(),depth=depth[ix].sum(),qc=ok.sum())
            d.update(dict(zip(common,z[ix].sum(0))))
            rows.append(d)
    save(pd.DataFrame(inventory),'visium_inventory'+('_ref' if ref else '')+('_strict' if strict else ''))
    save(pd.DataFrame(rows),'visium'+('_ref' if ref else '')+('_strict' if strict else ''))
    print(pd.DataFrame(inventory).groupby('study').eligible.agg(['sum','size']))
def collect_renal():
    K=ROOT/'program_discovery/spatial_reg/data'
    x=sparse.load_npz(K/'renal_matrix.npz').tocsr()
    g=pd.read_table(K/'renal_features.tsv').gene.tolist()
    obs=pd.read_pickle(K/'renal_cells.pkl.gz')
    qc=pd.read_table(ROOT/'assay_comparisons/spatial/renal_key_qc.tsv')
    bad=set(qc.loc[qc.participant_labels>1,'unit'])
    assert np.array_equal(x.sum(1).A1,obs.umi)
    common=[t for t in genes if t in g]
    P['xenium_cosmx']=['|'.join(sorted(set(t.split('|'))&set(common))) for t in P.cosmx]
    save(P,'programs')
    z=x[:,[g.index(t) for t in common]].toarray().astype(int)
    rows=[]
    for key,sub in obs.reset_index(drop=True).loc[~obs.unit.isin(bad).values].groupby('biopsy'):
        assert sub.unit.nunique()==1 and sub.group.nunique()==1
        for gate,ix in [('epithelial',sub.type=='Tubular'),('immune',sub.type.isin(['Myeloid','Lymphoid']))]:
            d=dict(study='GSE294965',field=key,unit=sub.unit.iloc[0],group=sub.group.iloc[0],gate=gate,profiles=ix.sum(),depth=sub.umi[ix].sum(),qc=len(sub))
            d.update(dict(zip(common,z[sub.index[ix]].sum(0))))
            rows.append(d)
    save(pd.DataFrame(rows),'xenium')
    print(pd.DataFrame(rows).groupby("group").unit.nunique())
if __name__=='__main__':
    collect_cosmx()
    collect_renal()
    collect_visium()
    collect_visium(True)
    collect_visium(False,True)
