"""Select source-disjoint donor triads from the pre-existing reference atlas, without inspecting expression scores."""
from pathlib import Path
import json,itertools,sys
import numpy as np
import pandas as pd
D=Path(__file__).resolve().parent
R=D.parents[1]
M=R/'reference_atlas/release'
N=R/'program_discovery/discovery'
X=R/'program_families/atlas'
F=X/'foundation'
C=R/'shared_response_figures/core/public'
O=D/'public';O.mkdir(exist_ok=True)
def read(p):return pd.read_table(p,keep_default_na=False,dtype={'unit':str,'diagnosis_code':str,'donor':str})
def save(df,name):df.to_csv(O/(name+'.tsv'),sep='\t',index=False,float_format='%.12g')
def linked():
    rows=np.load(M/'analysis_rows.npy',mmap_mode='r')
    assert len(rows)==23031807 and np.array_equal(rows,np.load(N/'population/archive_row.npy',mmap_mode='r'))
    h=read(F/'strata_clinical.tsv.gz'); s=read(N/'strata.tsv.gz'); u=read(M/'units.tsv')
    assert h.n.sum()==s.n.sum()==len(rows)
    keys='unit block project modality donor tissue reference_class disease diagnosis_code site treatment inflammation source_context scale'.split()
    # family matching has additional curated clinical labels in some strata. Join using stratum order and validate counts.
    g=s.groupby(keys,sort=False).n.sum().reset_index()
    assert len(h)==len(g)
    for k in ['unit','n','project','donor','modality','tissue']:assert (g[k].values==h[k].values).all(),k
    h=h.rename(columns={'n':'total'}).drop(columns='mapped')
    s['uid']=h.uid.values[s.groupby(keys,sort=False).ngroup().values]
    proj=read(R/'study_models/release/HiMOHub30_projects.tsv').set_index('id')
    assert len(proj)==260
    h['id']=h.project.map(proj.reset_index().set_index('project').id)
    assert h.id.nunique()==260
    reg=json.loads((R/'study_models/clinical/index/labels.json').read_text())
    update=[62,80,99,125,129,173,179,228,233]
    for i in update:
        k=R/f'study_models/clinical/index/{i}.npz'
        if not k.exists():k=R/f'clinical_groups/clinical/index/{i}.npz'
        m=np.load(k);dz='dx46' if 'dx46' in m else 'r_diagnosis'
        fields=reg[i]['fields']; dx=m[dz];donor=m['donor']
        cell=np.load(R/f'cellular_landscape/perstudy/data/{i}/cell.npz')['row']
        assert len(cell)==len(dx)==len(donor)==proj.loc[i,'profiles']
        start=0
        for a in u[u.project==proj.loc[i,'project']].sort_values('start').itertuples():
            la,lb=np.searchsorted(rows,[a.start,a.stop])
            if la==lb:continue
            stop=start+lb-la
            assert np.array_equal(rows[la:lb],cell[start:stop])
            idx=h.index[h.unit==a.unit]
            assert len(idx)==1 and h.loc[idx,'total'].iat[0]==stop-start
            assert np.unique(donor[start:stop]).size==np.unique(dx[start:stop]).size==1
            assert donor[start]>0 and dx[start]>0
            h.loc[idx,'donor']='linked_'+str(donor[start])
            h.loc[idx,'diagnosis_code']=fields[dz]['labels'][dx[start]-1]
            h.loc[idx,'role']='donor_count'
            if i==129:h.loc[idx,'tissue']='PBMC'
            start=stop
        assert start==len(cell)
    z=s.groupby(['uid','unit','lineage'],sort=False).agg(n=('n','sum'),mapped=('mapped','sum')).reset_index()
    z=z[(z.n>=10)&(z.mapped>=5000)]
    h=h[(h.role=='donor_count')&(h.donor!='')&(h.tissue!='')&(h.scale=='counts')].copy()
    h=h.sort_values(['total','uid'],ascending=[False,True]).drop_duplicates(['block','project','tissue','donor'])
    x=h.merge(z,validate='1:m',on=['uid','unit'])
    return proj,x,s
def audit(proj):
    key=read(R/'shared_response_figures/origin/source_key.tsv')
    aliases={b:r.source for r in key.itertuples() for b in r.blocks.split('|')}
    src=lambda b:aliases.get(b,b)
    member=set(read(X/'membership.tsv').block)
    screen=set(read(R/'response_endotypes/modules28/public/Module28_roster.tsv').block)
    prior=member|screen
    assert len(member)==40 and set(read(R/'figure_drawing/work/recurrence/cells.tsv').block)<=prior
    assert len(screen)==45
    a=proj[['project','source_group','diseases','profiles']].rename(columns={'source_group':'block'}).copy()
    a['source']=a.block.map(src)
    a['discovery_or_screen']=a.source.isin({src(b) for b in prior})
    a['accession']=a.project.str.split('/').str[-1]
    bulk=set()
    for f in [R/'figure_drawing/work/recurrence/bulk.tsv',C/'bulk_context_sources.tsv',C/'bulk_split_sources.tsv']:
        bulk.update(read(f).project.str.split('/').str[-1])
    t=R/'portal_figure/release/Submission/Supplementary_Table_8.xlsx'
    refs=pd.read_excel(t,sheet_name='Article links',keep_default_na=False)
    rec=pd.read_excel(t,sheet_name='Records',keep_default_na=False)
    def evidence(r):
        cols=['Reference ID','PMID','DOI']
        return {col+'='+str(v).lower() for col in cols for v in r[col] if v}
    refs_by_acc={acc:evidence(z) for acc,z in refs.groupby('Accession or identifier')}
    a['links']=a.accession.map(lambda v:refs_by_acc.get(v,set()))
    a['title']=a.accession.map(rec.groupby('Accession or identifier')['Dataset title'].first()).fillna('')
    a['bulk_id_match']=a.accession.isin(bulk)
    training_refs=set().union(*a[a.discovery_or_screen].links)
    bulk_refs=set().union(*(refs_by_acc.get(v,set()) for v in bulk))
    a['reference_overlap']=a.links.map(lambda l:'|'.join(sorted(l&(training_refs|bulk_refs))))
    a['links']=a.links.map(lambda l:'|'.join(sorted(l)))
    a['excluded']=a.discovery_or_screen|a.bulk_id_match|a.reference_overlap.ne('')
    save(a.reset_index(),'source_audit')
    return a
def cov(y):
    x=pd.get_dummies(y[['reference_class','diagnosis_code','treatment']],drop_first=True,dtype=float).values
    return np.c_[np.ones(len(y)),x,np.log(y.n/y.total),np.log(y.mapped/y.n)]
def candidates(x,a):
    rows=[]
    canonical=[('T','MonoMac',p) for p in ['B','NK','Epithelial','Fibroblast','Endothelial']]
    for (i,t,m),g in x[~x.id.isin(a.index[a.excluded])].groupby(['id','tissue','modality']):
        if g.donor.nunique()<8:continue
        L=sorted(g.groupby('lineage').size().loc[lambda s:s>=8].index)
        if len(L)<3:continue
        u=g.pivot(index='uid',columns='lineage',values='n').fillna(0)
        for triad in itertools.combinations(L,3):
            ix=u.index[u[list(triad)].min(axis=1)>0]
            if len(ix)<8:continue
            triad=next((c for c in canonical if set(c)==set(triad)),triad)
            q=g[g.uid.isin(ix)&g.lineage.isin(triad)]
            df=min(len(y)-np.linalg.matrix_rank(cov(y)) for _,y in q.groupby('lineage'))
            rows.append(dict(id=i,project=a.project[i],source=a.source[i],disease=a.diseases[i],tissue=t,modality=m,triad='|'.join(triad),canonical=triad in canonical and m=='cell',donors=len(ix),profiles=q.n.sum(),df=df,clinical='|'.join(sorted(q.diagnosis_code.unique())),treatment='|'.join(sorted(q.treatment.unique()))))
    d=pd.DataFrame(rows).sort_values(['canonical','donors','id','tissue','triad'],ascending=[False,False,True,True,True])
    save(d,'candidates')
    return d
if __name__=='__main__':
    p,x,s=linked();a=audit(p);d=candidates(x,a)
    print(d[d.df>=3].drop_duplicates('source').drop(columns=['project','source']).to_string(index=False))
    print(a.loc[d.id.unique(),['project','links','title']].to_string(index=False))
