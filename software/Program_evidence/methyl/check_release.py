from inventory import *
import scipy.stats as st
import hashlib
O=json.loads(Path('overlay.json').read_text());assert len(O)==50
for key,c in O.items():
 f=MX/key
 assert int(c['n'])==np.load(f/'matrix.npy',mmap_mode='r').shape[1]
 assert not c['manual'] and c['source']
 assert bool(c['fields']) != bool(c['reason'])
 assert not c['donors'] or len(c['donors'])==int(c['n'])
 for label,groups in c['fields'].items():
  assert label in c['context'] and len(groups)>=2
  cols=[idx for name,ix in groups.items() for idx in ix]
  assert all(1<=idx<=int(c['n']) for idx in cols) and len(set(cols))==len(cols)
  if c['donors']:
   individuals=[set(c['donors'][j-1]for j in ix)for ix in groups.values()]
   assert all(len(u)>=3 and 0 not in u for u in individuals)
   import itertools
   for ua,ub in itertools.combinations(individuals,2): assert ua==ub or ua.isdisjoint(ub)
  if c['idx'] in [1849,1933,1942]:
   labels=json.loads((f/'info.json').read_text())['labels']
   forbidden=set(['GSM1291186','GSM1291195'])|set(d.query("project=='GSE110607' and pair=='14'")['sample'])
   assert forbidden.isdisjoint([labels[j-1] for j in cols])
x=pd.read_table('final_materials.tsv');assert x.bins.sum()==4221855 and len(x)==95 and x.gse.nunique()==64
for name,count in [('final_programs',4505),('final_ifn_vs_s100',93),('matched_interactions',510),('cotwin_mean',None)]:
 r=pd.read_table(name+'.tsv')
 if count:assert r.eligible.sum()==count
 assert r.loc[~r.eligible,['p','q']].isna().all().all()
 z=r[r.eligible]
 assert np.isfinite(z[['effect','ci_low','ci_high','p','q','se']]).all().all()
 assert (z.ci_low<z.effect).all() and (z.effect<z.ci_high).all()
 assert np.max(np.abs(z.q-st.false_discovery_control(z.p.values)))<1e-8
 print(name,len(z),int(z.q.lt(.05).sum()))
a=pd.read_table('shared_panel.tsv')
assert (np.sign(a.loo_min)==np.sign(a.loo_max)).all()
print('Validated all methylation result families and group assignments.')
