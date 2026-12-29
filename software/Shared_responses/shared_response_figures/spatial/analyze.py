"""Independent spatial projections of the 15 response endotype replicated coordination programs.
From the repository root run source backend/env.sh then python shared_response_figures/spatial/analyze.py.
All inferences use biological units. Matrices are spatial only. Private intermediates remain local.
"""
from pathlib import Path
import itertools,hashlib,json,csv,gzip,collections
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix, csc_matrix
from scipy import stats
D=Path(__file__).resolve().parent
R=D.parents[1]
CACHE=R/'backend/spatial30/data'
OLD=R/'regulatory_evidence/spatial/intermediate'
P=D/'local'
P.mkdir(exist_ok=True)
def export(x,f,priv=False):
    x.to_csv((P if priv else D)/(f+'.tsv'),sep='\t',index=False,float_format='%.12g')
atlas=pd.read_table(R/'response_endotypes/modules28/public/Module28_atlas.tsv')
atlas=atlas[atlas.coordination.eq('Replicated')]
assert len(atlas)==15
mk=pd.read_table(R/'cross_tissue/spatial/genes.tsv')
mk=mk[~mk.score.isin(['IFN','S100'])]
markers={k:tuple(x.gene) for k,x in mk.groupby('score',sort=False)}
programs={x.program:tuple(g for g in x.genes.split('|') if g not in set(mk.gene))for x in atlas.itertuples()}
pairs=[]
for a,b in itertools.combinations_with_replacement(programs,2):
    shared=set(programs[a])&set(programs[b]) if a!=b else set()
    A,B=[tuple(k for k in programs[t] if k not in shared) for t in (a,b)]
    pairs.append((a,b,'Within' if a==b else 'Between',A,B,'|'.join(sorted(shared))))
assert len(pairs)==120 and min(min(len(i[3]),len(i[4])) for i in pairs)>=2
sets=list(dict.fromkeys([k for pair in pairs for k in pair[3:5]]))
idx1,idx2=np.array([(sets.index(p[3]),sets.index(p[4]))for p in pairs]).T
genes=sorted(set(sum(sets,())+tuple(mk.gene)))
gs=pd.DataFrame([[a,b,kind,'|'.join(A),'|'.join(B),removed] for a,b,kind,A,B,removed in pairs],columns=['a','b','kind','genes_a','genes_b','removed'])
export(gs,'Pair_definitions')
export(mk,'Marker_definitions')
export(atlas[['program','program_name','representatives','genes']],'Panel_definitions')

def get_meta():
    orig=sorted(OLD.glob('*.npz'))
    secsorted=sorted(x.stem for x in orig if str(np.load(x)['study'])=='GSE206391')
    items=[]
    for f in orig:
        o=np.load(f)
        study,src,group,dx,unit,sec=[str(o[k])for k in ('study','src','group','dx','donor','sec')]
        key=sec
        if study=='GSE206391':key='S206391-'+str(secsorted.index(sec)+1).zfill(2)
        if study=='CELLxGENE':key='SG-'+sec[1:].zfill(2)
        typ='Specimen' if src in ['Lung','Synovium']else'Donor'
        tissue='Skin' if src.startswith('Skin') else 'Salivary gland' if src=='Gland' else src
        items.append([key,study,src,tissue,dx,unit,typ,group,f])
    manifest=pd.read_table(R/'source_registry/tables/manifest.tsv')
    for k in ('252545','283945'):
        u=manifest[manifest.projects.eq('GEO/GSE'+k)]
        with gzip.open(u[u.name.str.contains('series_matrix')].path.iloc[0],'rt',errors='replace') as f:
            info={}
            for line in csv.reader(f,delimiter='\t'):
                if not line:continue
                if line[0]=='!Sample_geo_accession':info['gsm']=line[1:]
                if line[0]=='!Sample_characteristics_ch1':info[line[1].split(':')[0]]=[v.partition(':')[2].strip()for v in line[1:]]
                if line[0]=='!series_matrix_table_begin':break
        for _,row in pd.DataFrame(info).iterrows():
            study='GSE'+k
            if k=='252545':
                if row['disease state']!='Active celiac disease':continue
                src='Duodenum';dx='Active celiac disease';typ='Donor';unit=row['study subject_id']
            else:
                if row.disease!='CD':continue
                src='Intestine';dx='Crohn disease';typ='Specimen';unit=row.gsm
            u=hashlib.sha256((study+'|'+unit).encode()).hexdigest()[:16]
            items.append([row.gsm,study,src,src,dx,u,typ,'external',None])
    frame=pd.DataFrame(items,columns='key study src tissue dx unit unit_type group path'.split())
    assert len(frame)==159 and frame.key.is_unique
    return frame

def get_x(m):
    path=CACHE/m.key
    v=json.loads((path/'meta.json').read_text())
    raw=dict(np.load(path/'map.npz'))
    xy,dep,rich=raw['xy'],raw['depth'],raw['richness']
    assert v['grid']=='hex' and v['n']==len(dep) and len(np.unique(xy,axis=0))==len(xy)
    if m.path:
        z=dict(np.load(m.path))
        np.testing.assert_allclose(np.c_[z['col'],z['row']*np.sqrt(3)]*.5,xy)
        np.testing.assert_array_equal(z['umi'],dep)
        np.testing.assert_array_equal(z['det'],rich)
    else:
        assert v['project']=='GEO/'+m.study and v['condition'].startswith(m.dx)
    tok=np.load(path/'genes.npy');where={k:j for j,k in enumerate(tok)}
    use=[k for k in genes if k in where]
    data,ind,ptr=[np.load(path/(key+'.npy'),mmap_mode='r')for key in ('data','ind','ptr')]
    vec=np.zeros((len(dep),len(use)))
    for i,k in enumerate(use):
        j=where[k];sl=slice(ptr[j],ptr[j+1])
        vec[ind[sl],i]=data[sl]
    if m.path:
        check=pd.DataFrame(z['counts'],columns=z['genes']).dropna(axis=1)
        both=sorted(set(check.columns)&set(use));assert len(both)>=90
        np.testing.assert_array_equal(check[both].values,pd.DataFrame(vec,columns=use)[both].values)
    return xy,dep,rich,pd.DataFrame(np.log2(1+vec*1e4/dep[:,None]),columns=use)

def analyze(m):
    xy,dep,rich,z=get_x(m);n=len(dep)
    def score(v):
        hit=[k for k in v if k in z]
        if len(hit)>=.8*len(v):return z[hit].mean(1).values
        return np.full(n,np.nan)
    raw=np.column_stack([score(g) for g in sets])
    ctrl=np.column_stack([score(g)for g in markers.values()])
    tech=np.c_[np.ones(n),np.log(dep),np.log(rich)]
    full=np.c_[tech,ctrl[:,np.isfinite(ctrl).all(0)]]
    adj=lambda a,b:a-b@np.linalg.pinv(b)@np.nan_to_num(a)
    markers_only=adj(ctrl,tech)
    expr=adj(raw,full)
    ix=np.array([sets.index(g)for g in programs.values()])
    Q=np.c_[expr,adj(raw,tech),markers_only]
    e=cKDTree(xy).query_pairs(4.001,output_type='ndarray')
    distance=np.linalg.norm(xy[e[:,0]]-xy[e[:,1]],axis=1)
    assert distance.min()>.99
    vals=[];sizes=[]
    for mask in [distance<=1.01,(distance>3.01)&(distance<=4.01)]:
        u,v=e[mask].T
        assert len(u)>=20
        sizes.append(len(u))
        w=np.bincount(e[mask].ravel(),minlength=n)
        centered=Q-(w@Q)/w.sum()
        sd=np.sqrt(w@(centered**2)/w.sum())
        Z=centered/np.where(sd>1e-8,sd,np.nan)
        net=csr_matrix((np.ones(len(u)),(u,v)),shape=(n,n));net+=net.T
        adjcorr=Z.T@(net@Z)/w.sum()
        vals.append(np.r_[adjcorr[idx1,idx2],adjcorr[len(sets)+idx1,len(sets)+idx2],adjcorr[np.ix_(ix,np.arange(Q.shape[1]-len(markers),Q.shape[1]))].ravel()])
    meas=[[a,b,k,'Adjusted']for a,b,k,*_ in pairs]+[[a,b,k,'Depth']for a,b,k,*_ in pairs]+[[a,b,'Marker','Adjusted']for a in programs for b in markers]
    y=pd.DataFrame(meas,columns=['a','b','kind','model'])
    y['near'],y['far']=vals
    y['gap']=vals[0]-vals[1]
    y['key']=m.key
    return y,[m.key,n,*sizes,full.shape[1]-3,'|'.join(k for k in genes if k not in z)]

def make_data():
    aux=get_meta()
    records=[];cov=[]
    for j,m in enumerate(aux.itertuples()):
        a,b=analyze(m);records.append(a);cov.append(b)
        if j%25==0:print('verified',j,m.study,flush=True)
    meta=aux.drop(columns='path').merge(pd.DataFrame(cov,columns='key spots near_edges far_edges markers missing'.split()),on='key')
    export(meta,'sections',True)
    scope=meta.groupby(['study','src','tissue','unit_type','group'],as_index=False).agg(sections=('key','size'),units=('unit','nunique'),spots=('spots','sum'),min_markers=('markers','min'),max_markers=('markers','max'))
    export(scope,'Scope')
    z=meta[meta.group.isin(['disease','lesion'])]
    assert len(z)==77 and z.unit.nunique()==57 and z.spots.sum()==80197
    assert meta[meta.group.eq('external')].unit.nunique()==29
    print(scope.to_string(index=False),flush=True)
    q=pd.concat(records).merge(meta.drop(columns='missing'),on='key')
    export(q,'edges',True)
    agg=q.groupby(['study','src','tissue','unit_type','group','unit','a','b','kind','model'],as_index=False)[['near','far','gap']].mean()
    export(agg,'units',True)
    return agg
if __name__=='__main__':make_data()
