"""Read only 30 columns from each count matrix. No donor identifiers are exported."""
from analyze import *
from scipy import sparse as sp
import json
R=D.parents[1];A=R/'program_discovery/discovery/population';P=R/'cellular_landscape/perstudy'
ref=np.load(R/'reference_atlas/release/analysis_rows.npy',mmap_mode='r')
assert len(ref)==23031807 and np.array_equal(ref,np.load(A/'archive_row.npy',mmap_mode='r'))
genes=load('programs').query("short=='IL1R2 response'").genes.iloc[0].split('|')
ix=pd.Index((P/'genes.txt').read_text().splitlines()).get_indexer(genes);assert min(ix)>=0
cv=np.load(P/'cover.npy',mmap_mode='r')
q="program=='IL1R2 response' and left=='MonoMac' and right=='DC'"
Y=load('source_scores').query(q+" and status=='Combined'")
H=load('paired_check').query(q)
k=load('source_key');k=k[k.source.isin(set(Y.source)|set(H.source))]
tr={b:r.source for r in k.itertuples() for b in r.blocks.split('|')}
m,X=pd.read_pickle(R/'cellular_landscape/core27/private/scores.pkl')
m=m[(m.role=='donor_count')&(m.scale=='counts')&(m.modality=='cell')&m.reference_class.isin(['control','case'])&m.block.isin(tr)&m.lineage.isin(['DC','MonoMac'])&~m.tissue27.isin(['CSF','No site','Joint fluid','Marrow','Peritoneum','Lymph node'])]
m=m[np.isfinite(X[m.index,15])].reset_index(drop=True)
m['source']=m.block.map(tr)
m['area']=np.where(m.tissue27=='Blood','Blood','Tissue')
keys=list(m.columns[1:15])+['cluster']
vocab=json.loads((A/'categories.json').read_text())
ar={g:np.load(A/(g+'.npy'),mmap_mode='r')for g in keys+['neighbour_vote','subcluster_vote','total']}
lookup=pd.DataFrame({g:pd.Index(vocab[g]).get_indexer(m[g])for g in keys})
assert (lookup.values>=0).all() and not lookup.duplicated().any()
cat=pd.read_table(R/'cellular_landscape/design/public/clusters.tsv').set_index('cluster')
units=pd.read_table(P/'units.tsv',dtype={'unit':str});units=units[(units.keep>0)&units.unit.isin(m.unit)]
cl=pd.Index(vocab['cluster']).get_indexer(m.cluster.unique())
N=np.zeros((len(m),5));V=np.zeros((len(m),5,30))
from concurrent.futures import ThreadPoolExecutor
def one(u):
    sl=slice(u.a,u.b)
    mask=np.isin(ar['cluster'][sl],cl)
    z=np.flatnonzero(mask)
    L=lookup[lookup.unit==vocab['unit'].index(u.unit)]
    t=pd.DataFrame({g:ar[g][sl][z]for g in keys}).merge(L.reset_index(),on=keys,how='left',validate='m:1')
    obs=t['index'].to_numpy()
    ids=obs[np.isfinite(obs)].astype(int)
    z=z[np.isfinite(obs)]
    assert ids.size
    root=P/'data'/str(u.id)/str(u.Index)
    ptr,ind,val=[np.load(root/(v+'.npy'),mmap_mode='r')for v in ['ptr','row','value']]
    depth=ar['total'][sl]
    arr=np.zeros((u.keep,30),dtype='f')
    for j,col in enumerate(ix):
        r=slice(ptr[col],ptr[col+1]);i=ind[r]
        arr[i,j]=val[r]  # cellular landscape matrix.py runs norm() in place.
    coverage=cv[u.Index,ix]
    assert coverage.sum()>=24
    arr=arr[z].astype(float)
    strong=(ar['neighbour_vote'][sl][z]>=.90)&(ar['subcluster_vote'][sl][z]>=.80)
    mapped,pd_id=np.unique(ids,return_inverse=True)
    for j,ok in enumerate([np.ones(len(z)),strong,ar['subcluster_vote'][sl][z]>=.8, ar['neighbour_vote'][sl][z]>=.90, ar['subcluster_vote'][sl][z]>=.65]):
        mat=sp.csr_matrix((ok.astype(float),(pd_id,np.arange(len(z)))),shape=(len(mapped),len(z)))
        N[mapped,j]=mat.sum(1).A1
        V[mapped,j]=mat@arr/coverage.sum()
    return 1
with ThreadPoolExecutor(4)as pool:
    for i,n in enumerate(pool.map(one,units.itertuples())):
        if i%250==0:print(i,len(units),flush=True)
np.testing.assert_array_equal(N[:,0],m['count'])
# All gene terms include their program denominator. Unmeasured terms contribute zero to the sum, not a zero expression estimate.
m['label']=m.cluster.map(cat.name)
mm=m.lineage.eq('MonoMac');dc=~mm
options={'All':np.ones(len(m),bool),'Strict votes':np.ones(len(m),bool),
'Conventional DC':mm|m.cluster.isin(['DC.01','DC.03','DC.04']),
'Monocytes':dc|m.label.str.contains('monocytes'),'Macrophages':dc|m.label.str.contains('macrophages'),
'Without CLEC10A':~m.label.str.contains('CLEC10A'),'Without C1QA':~m.label.str.contains('C1QA'),
'Without VCAN':~m.label.str.contains('VCAN'),'Without migratory DC':~m.label.str.contains('CCR7'),
'Without plasmacytoid DC':~m.label.str.contains('plasmacytoid')}
options.update({n:np.ones(len(m),bool) for n in ['Subtype vote 80','Neighbour vote 90','Subtype vote 65']})
options.update({'Omit '+c:~m.cluster.eq(c) for c in sorted(m.cluster.unique())})
results=[];diag=[];detail=[];pc=[]
for typ,ok in options.items():
    j={'Strict votes':1,'Subtype vote 80':2,'Neighbour vote 90':3,'Subtype vote 65':4}.get(typ,0)
    h=m.loc[ok].copy()
    val=pd.DataFrame(V[ok,j],index=h.index,columns=genes);val['n']=N[ok,j]
    z=h[['source','area','donor','lineage']].join(val)
    z=z.groupby(['source','area','donor','lineage']).sum()
    z=z[z.n>=10]
    sc=z[genes].div(z.n,axis=0)
    d=(sc.xs('MonoMac',level=-1)-sc.xs('DC',level=-1)).dropna()
    for (s,a),e in d.groupby(level=[0,1]):
        if len(e)<5:continue
        if s in set(H.source):continue
        results.append([typ,s,a,len(e),e.values.sum(1).mean(),*e.mean().tolist()])
    for s in H.source:
        if s not in d.index.get_level_values(0) or len(d.loc[s].index.get_level_values(0).unique())<2:continue
        dd=d.loc[s]
        u=dd.loc['Blood'];v=dd.loc['Tissue']
        ids=u.index.intersection(v.index)
        if len(ids)<5:continue
        for a,data in [('Blood',u.loc[ids]),('Tissue',v.loc[ids]),('Change',v.loc[ids]-u.loc[ids])]:
            y=data.values.sum(1)
            pc.append([typ,s,a,len(ids),y.mean(),stats.sem(y),*data.mean().tolist()])
    if typ=='All':
        df=pd.DataFrame(V[:,0],columns=genes)
        df['score']=df.sum(axis=1)
        df['n']=N[:,0]
        df=m[['source','area','cluster','donor','lineage','label']].join(df)
        z=df.groupby(['source','area','cluster','lineage','label']).agg(score=('score','sum'),n=('n','sum'),donors=('donor','nunique')).reset_index()
        z['mean']=z.score/z.n
        save(z[z.donors>=5],'cluster_scores')
r=pd.DataFrame(results,columns=['test','source','area','donors','diff']+genes)
p=pd.DataFrame(pc,columns=['test','source','area','donors','diff','se']+genes)
base=r[r.test=='All'].set_index('source').loc[Y.source]
print('Max discrepancy',abs(base['diff'].values-Y['diff'].values).max())
np.testing.assert_allclose(base['diff'].values,Y['diff'].values,atol=1e-6,rtol=1e-5)
np.testing.assert_allclose(p.loc[(p.test=='All')&(p.area=='Change'),'diff'],H.change_diff,atol=1e-6,rtol=1e-5)
save(r,'gene_terms');save(p,'paired_terms')
