"""Orthogonal follow-up of the locked branch assignments, without refitting branches."""
from load28 import *
import statsmodels.api as sm
from scipy import stats as st
import importlib.util
W=D.parent
sys.path.insert(0,str(W/'clinical28'))
import extract as ms
tree=pd.read_table(W/'endotypes28/public/Gradient28_tree.tsv')
tree=tree[tree.branch.notna()|tree.program.eq('IFN response')]
tree['branch']=tree.branch.fillna('IFN response')
assert len(tree)==24 and not any(set(panels['Shared'])&set(g.split('|'))for g in tree.genes)
order=['Early stress','S100 and complement','Cytotoxic and CD1','ITLN2 and PDPN','CA2 and PLVAP','IFN response']
def prep():
 t,_,m,_,u=pd.read_pickle(W/'clinical28/private/inputs.pkl')
 _,x=pd.read_pickle(old/'phenotype/private/IBD.pkl');x=x.loc[t.index]
 target=set('|'.join(tree.genes).split('|'))
 en=pd.read_table(B/'reference_atlas/core/ensembl.tsv').drop_duplicates('gene',keep=False).set_index('gene').id
 keep={en[k]:k for k in target if k in en}
 y=ms.counts(ms.P/next(iter(ms.files)),keep).loc[m.index]
 blood=ms.counts(ms.paths[ms.blood],keep)
 blood.index=blood.index.str.extract('^MSCCR_reGRID_([0-9]+)$',expand=False)
 blood=blood.loc[u.index]
 ref=m.groupby('pid').nancy.transform('count').eq(0)
 cal=[x,y.loc[ref],blood.loc[blood.index.isin(m.loc[ref,'pid'])]]
 usable=set.intersection(*[set(df.columns[df.std(ddof=0)>0]) for df in cal])
 g={i.program:sorted(set(i.genes.split('|'))&usable) for i in tree.itertuples()}
 assert all(len(g[v.program])>=max(4,2*v.exclusive/3)for v in tree.itertuples()),[(v.program,len(g[v.program]),v.exclusive) for v in tree.itertuples()]
 output(pd.DataFrame([[v.branch,v.program,v.exclusive,len(g[v.program]),'|'.join(g[v.program])] for v in tree.itertuples()],columns='axis program target measured genes'.split()),'matchedgenes')
 scores=[]
 for raw,baseline in zip([x,y,blood],cal):
  def norm(a):
   h=a.loc[baseline.index];return (a-h.mean())/h.std(ddof=0)
  z=norm(raw[sum(g.values(),[])])
  a=norm(pd.DataFrame({k:z[gl].mean(1) for k,gl in g.items()}))
  r=norm(pd.DataFrame({k:a[v.program].mean(1) for k,v in tree.groupby('branch')}))
  assert np.isfinite(r).all().all()
  scores.append(r[order])
 t=t.copy();t['site']=t.tissue.str.replace('ileum neoterminal','ileum')
 pd.to_pickle((t,m,*scores),P/'bridge.pkl')
def slope(d,k,ref):
 # outcome = standardized module score. Average each subject over all of their records
 # equally. Restrict to individuals with multiple sites collected on the same visit.
 base=pd.get_dummies(d.site,dtype=float)
 x=pd.concat([d[ref],base],axis=1)
 x=x-x.groupby(d.visit_key).transform('mean')
 from scipy.linalg import qr
 p=qr(x.to_numpy()[:,1:],mode='economic',pivoting=True)[2][:np.linalg.matrix_rank(x.to_numpy()[:,1:])]
 x=x.iloc[:,[0]+[1+i for i in p]]
 assert np.linalg.matrix_rank(x)==x.shape[1]
 z=d[k]-d.groupby('visit_key')[k].transform('mean')
 w=1/d.groupby('pid').pid.transform('size')
 fit=sm.WLS(z,x,weights=w).fit(cov_type='cluster',cov_kwds={'groups':d.pid},use_t=True)
 return [fit.params.iloc[0],*fit.conf_int().iloc[0],fit.pvalues.iloc[0]]
def run():
 t,m,X,Y,blood=pd.read_pickle(P/'bridge.pkl')
 rows=[];corr=[]
 for name,l,h in [('IBDome',t,X),('MSCCR',m.dropna(subset='nancy').copy(),Y)]:
  if name=='MSCCR':l['visit_key']=l.pid;l['injury']=l.nancy/4
  d=l.join(h)
  for group,a in [('Both',d),*d.groupby('dx')]:
   f=a.loc[a.groupby('visit_key').site.transform('nunique')>=2].copy()
   for k in order:
    rows.append([name,group,k,len(f),f.pid.nunique(),f.visit_key.nunique(),*slope(f,k,'injury')])
  if name=='MSCCR':
   q=d.groupby('pid').first()
   w=d[order].groupby(d.pid).mean()
   for typ in ['Both','CD','UC']:
    sel=q.index if typ=='Both' else q.index[q.dx==typ]
    ix=sel.intersection(blood.index)
    for k in order:
     for other in order:
      r,p=st.spearmanr(w.loc[ix,k],blood.loc[ix,other])
      corr.append([typ,k,other,len(ix),r,p])
 r=pd.DataFrame(rows,columns='study dx axis samples people visits beta lo hi p'.split())
 r['q']=st.false_discovery_control(r.p)
 output(r,'injury')
 print(r[r.dx=='Both'].round(4).to_string(index=False))
 c=pd.DataFrame(corr,columns='dx tissue_axis blood_axis people rho p'.split())
 c['q']=st.false_discovery_control(c.p)
 print(c[(c.dx=='Both')&(c.tissue_axis==c.blood_axis)].round(4))
 output(c,'blood')
if __name__=='__main__':prep();run()
