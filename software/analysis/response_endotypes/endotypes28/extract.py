"""Reconstruct study-specific case series from the fixed bulk collection."""
from pathlib import Path
import numpy as np, pandas as pd, sys
D=Path(__file__).resolve().parent
Q=D/'private'; P=D/'public'; R=D.parents[1]
sys.path.insert(0, str(R/'program_catalog/discovery'))
import transfer as tx
from collections import Counter
cat=pd.read_table(R/'regional_validation/landscape/catalog.tsv').set_index('signature')
assert all(cat.loc[k,'genes'].split('|')==v for k,v in tx.gs.items())
names=dict(cat.short)
def out(t,key):
    t.to_csv(P/('Gradient28_'+key+'.tsv'),sep='\t',index=False,float_format='%.10g')
    return t
def z(t):
    sd=t.std(ddof=0)
    return (t-t.mean())/(sd if np.ndim(sd)==0 else sd.replace(0,np.nan))
def main():
    x=tx.plans.assign(n1=tx.plans.n1.astype(int)).query('n1>=15').sort_values(['n1','idx'],ascending=[False,True]).drop_duplicates('block').copy()
    assert x.project.is_unique
    m=tx.meta.query('arm=="case"').merge(x,on='idx')
    u=pd.read_table(R/'source_registry/tables/geo_samples.tsv.gz',dtype=str,usecols=['sample_id','project','donor_id','donor_field','biosample'],keep_default_na=False).rename(columns={'sample_id':'sample'})
    m=m.merge(u,how='left',on=['project','sample'],validate='1:1')
    s=pd.read_pickle(R/'tissue_niches/expression/private/clinical.pkl')
    subset=s.query('project=="GEO/GSE76925" and arm=="case"').set_index('subject').donor
    valid=m.project.eq('GEO/GSE76925')
    m.loc[valid,'donor_id']=m.loc[valid,'sample'].map(subset)
    m.loc[valid,'donor_field']='ID'
    assert m['sample'].is_unique and m.biosample.replace('',None).dropna().is_unique and m.donor_id.notna().all()
    key=m.groupby('project').donor_id.apply(lambda g:g.ne('').all() and g.is_unique)
    x['donors']=x.project.map(key)
    testdx=set(x.loc[x.donors,'disease_id'])
    x['held']=x.disease_id.isin(testdx)
    x['split']=np.where(x.donors,'Donors',np.where(x.held,'Samples','Learning'))
    assert not x.loc[x.held,'block'].isin(x.loc[~x.held,'block']).any()
    dx={'01.01':'Rheumatoid arthritis','01.02':'Lupus','01.03':'Axial spondyloarthritis','01.04':'Sjögren disease','01.05':'Systemic sclerosis','01.07':'Dermatomyositis','01.08':'Behçet disease','01.11':'Still disease','01.12':'ANCA vasculitis','02.01':'Crohn disease','02.02':'Ulcerative colitis','02.05':'Biliary cholangitis','02.06':'Steatohepatitis','02.07':'Acute pancreatitis','02.09':'Coeliac disease','03.01':'Asthma','03.02':'COPD','04.01':'Multiple sclerosis','06.01':'Psoriasis','06.02':'Atopic dermatitis','06.06':'Hidradenitis','07.01':'IgA nephropathy','07.02':'Lupus nephritis','08.04':'Oral lichen planus','09.01':'Sepsis'}
    x['diagnosis']=x.disease_id.map(dx)
    assert x.diagnosis.notna().all()
    x=x.rename(columns={'compartment':'site','block':'source','n1':'n','disease_id':'dx'})
    x['donor_field']=x.project.map(m.groupby('project').donor_field.first()).where(x.donors,'')
    print(x.groupby('split').agg({'diagnosis':'nunique','source':'nunique','n':'sum'}))
    print(x.groupby(['split','diagnosis']).n.agg(['sum','size']))
    print(x[x.donors][['project','diagnosis','n','donor_field']])
    score={};genes={};cover=[]
    for a in x.itertuples():
        _,v=tx.design(next(f for f in tx.plans.itertuples() if f.idx==a.idx))
        y=z(v.xs('case',level=0)).dropna(axis=1)
        assert len(y)==a.n and np.isfinite(y.values).all()
        assert set(y.index)==set(m.loc[m.idx==a.idx,'sample'])
        genes[a.project]=y
        sc={}
        for k,gl in tx.U.items():
            ok=sorted(set(y.columns).intersection(gl))
            yes=len(ok)>=max(4,2*len(gl)/3)
            sc[k]=y[ok].mean(axis=1) if yes else np.nan
            cover.append([a.project,a.diagnosis,a.split,k,names[k],len(tx.gs[k]),len(gl),len(ok),yes,'|'.join(ok)])
        score[a.project]=z(pd.DataFrame(sc))
    tab=pd.DataFrame(cover,columns='project diagnosis split signature program original exclusive measured scored genes'.split())
    out(tab,'assays')
    out(x['project source idx diagnosis site assay platform n split donor_field'.split()],'cohorts')
    pd.to_pickle((x,score,genes,m),Q/'data.pkl')
if __name__=='__main__':main()
