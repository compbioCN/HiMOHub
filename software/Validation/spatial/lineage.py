"""Donor-level atlas context. Prior named reference atlas only, matched epithelial and T-cell profiles."""
from analyze import *
from scipy.sparse import load_npz
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
# Fixed prefix bytes preserve the published IDs across directory renames.
UNIT_ID_PREFIX = bytes.fromhex("7374657035355f")

def collect():
    R=D.parents[1]
    A=R/'program_families/atlas'; M=R/'reference_atlas/release'; N=R/'program_discovery/discovery'; F=A/'foundation'
    rows=np.load(M/'analysis_rows.npy',mmap_mode='r')
    assert len(rows)==23031807 and np.array_equal(rows,np.load(N/'population/archive_row.npy',mmap_mode='r'))
    def rd(path):return pd.read_table(path,dtype={'unit':str,'donor':str},keep_default_na=False)
    h=rd(F/'strata_clinical.tsv.gz');r=rd(F/'all_rows_lineage.tsv.gz')
    assert h.n.sum()==23031807 and r.n.sum()==15742936
    alias={b:r.source for r in rd(R/'shared_response_figures/origin/source_key.tsv').itertuples() for b in r.blocks.split('|')}
    h=h[(h.role=='donor_count')&(h.donor!='')&h.tissue.str.contains(r'skin|colon|ileal|ileum|intestin|rectum')&(h.modality=='cell')&(h.scale=='counts')].copy()
    h['organ']=np.where(h.tissue.str.contains('skin'),'Skin','Intestine')
    h['source']=h.block.map(lambda b:alias.get(b,b))
    h=h.rename(columns={'n':'total'}).drop(columns=['mapped'])
    r=r[(r.n>=10)&(r.mapped>=5000)&r.lineage.isin(['Epithelial','T'])]
    x=h.merge(r,on=['uid','unit'],validate='1:m')
    x=x[x.groupby('uid').lineage.transform('nunique')==2].reset_index(drop=True)
    genes=ps['Cytotoxic']
    ids=pd.Index(rd(A/'cells/genes.tsv').gene).get_indexer(genes);assert ids.min()>=0
    meas=load_npz(A/'cells/measured.npz').tocsr()[:,ids];units=rd(M/'units.tsv')
    Z=np.full((len(x),len(genes)),np.nan)
    def task(item):
        u,y=item
        avail=meas[units.index[units.unit.eq(u)][0]].toarray().ravel().astype(bool)
        m=load_npz(F/'by_class'/f'{u}.npz')[y.unit_row.values]
        np.testing.assert_allclose(m.sum(1).A1,y.mapped)
        Z[np.ix_(y.index,avail)]=m[:,ids[avail]].toarray()
    with ThreadPoolExecutor(4) as pool:list(pool.map(task,x.groupby('unit')))
    x[genes]=Z
    x=x.dropna(subset=genes)
    uid=x.sort_values(['total','uid'],ascending=[False,True]).drop_duplicates(['source','donor','organ']).uid
    x=x[x.uid.isin(uid)].copy()
    # Avoid counting an overlapping source twice. Use its single largest eligible project.
    pick=x.groupby(['source','organ','project']).uid.nunique().reset_index().sort_values(['uid','project'],ascending=[False,True]).drop_duplicates(['source','organ'])
    x=x.merge(pick.drop(columns='uid'),on=['source','organ','project'],validate='m:1')
    x=x[x.groupby(['source','organ']).uid.transform('nunique')>=5].copy()
    x['key']=x.uid.map(lambda u:sha256(UNIT_ID_PREFIX + str(u).encode("utf-8")).hexdigest()[:16])
    save(x[['project','source','organ','key','reference_class','disease','lineage','n','mapped']+genes],'atlas_counts')
def analyze():
    x=read('atlas_counts')
    genes=ps['Cytotoxic']
    x['other']=x[genes].sum(1)-x['IL32']
    x['IL32_cpm']=1e6*x.IL32/x.mapped
    x['remainder_cpm']=1e6*x.other/x.mapped
    x['IL32_fraction']=x.IL32/(x.other+x.IL32)
    x['logcpm']=np.log2(x.IL32_cpm+1)
    x['logodds']=np.log2(x.IL32.where(x.IL32>0)/x.other.where(x.other>0))
    g=['project','source','organ','key','reference_class','disease']
    m=x.set_index(g+['lineage'])[['IL32_cpm','remainder_cpm','IL32_fraction','logcpm','logodds','n']].unstack()
    m.columns=['_'.join(c) for c in m.columns]
    for j in ['logcpm','logodds']:m[j+'_delta']=m[j+'_Epithelial']-m[j+'_T']
    m=m.reset_index()
    save(m,'atlas_units')
    t=m.groupby(['organ','project','source']).agg(donors=('key','size'),n_odds=('logodds_delta','count'),E_median_cpm=('IL32_cpm_Epithelial','median'),T_median_cpm=('IL32_cpm_T','median'),delta_mean=('logcpm_delta','mean'),delta_median=('logcpm_delta','median'),odds_median=('logodds_delta','median'),E_profiles=('n_Epithelial','sum'),T_profiles=('n_T','sum')).reset_index()
    print(t.drop(columns=['source']).to_string(index=False)[:1750])
    save(t,'atlas_studies')
def atlas_tests():
    x=read('atlas_counts')
    z=x.set_index(['organ','source','key','lineage']).sort_index()
    a,b=[z.xs(k,level='lineage') for k in ['Epithelial','T']]
    assert a.index.equals(b.index)
    cols=ps['Cytotoxic']
    out=[]
    for feature in cols:
        for metric in ['logCPM','logOR']:
            def score(y):
                if metric=='logCPM':return np.log2(1.+1.e6*y[feature]/y.mapped)
                return np.log2(y[feature].where(y[feature]>0)/y[[k for k in cols if k!=feature]].sum(1).replace(0,np.nan))
            d=(score(a)-score(b)).rename('delta').reset_index().merge(a.reference_class.reset_index(),on=['organ','source','key'])
            for subset in ('all','case'):
                temp=d.loc[d.reference_class.eq('case')] if subset=='case' else d
                u=temp.groupby(['organ','source']).delta.agg(['median','count']).reset_index()
                u=u[u['count']>=5]
                sk=u.loc[u.organ=='Skin'];it=u.loc[u.organ=='Intestine']
                rec=dict(feature=feature,measure=metric,subset=subset,skin_sources=len(sk),gut_sources=len(it),skin_donors=sk['count'].sum(),gut_donors=it['count'].sum(),p=np.nan)
                if min(len(sk),len(it))>=3:
                    x1,x2=sk['median'].values,it['median'].values
                    dv=x1.mean()-x2.mean()
                    p=np.mean(np.abs(contrasts(len(x1),len(x2))@np.r_[x1,x2])>=abs(dv)-1.e-9)
                    ci=stats.ttest_ind(x1,x2,equal_var=False).confidence_interval()
                    rec.update(skin=x1.mean(),gut=x2.mean(),delta=dv,lo=ci.low,hi=ci.high,p=p,skin_below_zero=(x1<0).sum(),gut_below_zero=(x2<0).sum())
                out.append(rec)
    q=pd.DataFrame(out)
    q['q']=q.groupby('subset').p.transform(bh)
    save(q,'atlas_tests')
    print(q[q.feature=='IL32'].to_string(index=False))
    print(q[(q['q']<.05)&q.subset.eq('all')][['feature','measure','delta','p','q']].to_string(index=False))
if __name__=='__main__':
    import sys
    if '--collect' in sys.argv:collect()
    analyze()
    atlas_tests()
