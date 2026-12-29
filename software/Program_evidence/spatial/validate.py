"""Recalculate aggregate contrasts from compact, exportable tables."""
from pathlib import Path
from itertools import product
import hashlib
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

ROOT=Path(__file__).resolve().parent
read=lambda name:pd.read_table(ROOT/(name+'.tsv'))

def verify():
    ref=ROOT.parents[1]/'matrix_workspace/refs/reference47.json'
    assert hashlib.sha256(ref.read_bytes()).hexdigest()==(ROOT/'reference_sha256.txt').read_text().split()[0]
    coverage=read('coverage')
    genes=read('genes')
    assert len(coverage)==255 and not coverage.duplicated(['program','project']).any()
    assert len(genes)==22 and genes.program.value_counts().tolist()==[11,11]
    focus=coverage[coverage.program.isin(genes.program)]
    assert (focus.shared==11).all() and focus.specific_protein_genes.isna().all()
    for s in focus.itertuples():
        assert set(s.common_genes.split('|'))==set(genes[genes.program==s.program].gene)
    x=read('field_linkage')
    assert x.id.is_unique and x[['fluorescence','exact','depth_ok','used']].sum().tolist()==[879319,855662,847739,847698]
    assert np.all(np.diff(x[['fluorescence','exact','depth_ok','used']],axis=1)<=0)
    assert (x.used>=50).sum()==541 and x.record.nunique()==24
    f=read('fields')
    assert len(f)==541*96 and not f.isna().any().any()
    assert f.drop_duplicates('id').cells.sum()==x.used.sum()
    keys=['project','weights','layer','program','target']
    assert not f.duplicated(keys+['id']).any()
    p=f.pivot(index=['id','target','layer','weights'],columns='program',values='r')
    np.testing.assert_allclose(p['S100 inflammatory response']-p['Interferon response'],p['S100 minus interferon'],atol=2e-9)
    np.testing.assert_allclose(p['S100A8 and S100A9']-p['Remaining S100 program genes'],p['S100A8 and S100A9 minus remaining genes'],atol=2e-9)
    sp=f.groupby(keys+['record','group_code']).r.mean().reset_index()
    u=sp.groupby(keys+['record']).r.mean().reset_index()
    assert len(sp)==31*96 and len(u)==24*96
    np.testing.assert_allclose(u.r,read('units').r,atol=2e-9)
    sums=read('summary')
    tab=sp[sp.project=='GSE314158'].pivot(index=keys+['record'],columns='group_code',values='r').reset_index()
    tab['r']=tab.LS-tab.NL
    for label,feed in [('overall',u),('skin LS minus NL',tab)]:
        agg=sums[sums.analysis==label].set_index(keys)
        np.testing.assert_allclose(feed.groupby(keys).r.mean().sort_index(),agg.sort_index().effect,atol=2e-9)
        for key,rows in feed.groupby(keys):
            effect=rows.r.values
            null=np.array(list(product([-1,1],repeat=len(effect))))@effect
            assert abs(np.mean(abs(null)>=abs(effect.sum())-1.e-10)-agg.loc[key,'p'])<1e-9
    for _,grp in sums.groupby(['weights','family','analysis']):
        np.testing.assert_allclose(false_discovery_control(grp.p),grp.q,atol=2e-9)
    gates=read('gated_counts')
    assert gates.groupby('id').cells.sum().le(x.set_index('id').loc[sorted(gates.id.unique())].used).all()
    g=gates.pivot(index=['project','record','group_code','id'],columns='gate',values=['pair','other','S100A8','S100A9'])
    result=read('allocation')
    for gene in ['pair','S100A8','S100A9']:
        a,b,c,d=[g[k].iloc[:,j] for k,j in [(gene,1),('other',1),(gene,0),('other',0)]]
        total=a+b+c+d
        n=(a*d/total).groupby(level=[0,1,2]).sum()
        den=(b*c/total).groupby(level=[0,1,2]).sum()
        by_unit=np.log2(n/den).groupby(level=[0,1]).mean()
        ratio=2**by_unit.groupby(level=0).mean()
        np.testing.assert_allclose(ratio.values,result[result.test==gene].odds_ratio.values,atol=2e-9)
    pair=read('panel_fields')
    assert len(pair)==541*6 and pair.drop_duplicates('id').cells.sum()==847698
    pg=read('panel_genes')
    cnt=pg.groupby(['project','program']).size()
    assert cnt.equals(focus.set_index(['project','program']).measured.sort_index())
    pooled=pair.groupby(['project','program','record','group_code']).r.mean().groupby(level=[0,1,2]).mean().groupby(level=[0,1]).mean()
    np.testing.assert_allclose(pooled.values,read('panel_summary').effect,atol=2e-9)
    assert read('skin_qc').drop_duplicates('id').cells.sum()==37407
    print('Verified reference, 255 panel matches, RNA and fluorescence linkage, 541 fields, 31 specimens, 24 units, 384 summaries and 9 allocation estimates.')

if __name__=='__main__':
    verify()
