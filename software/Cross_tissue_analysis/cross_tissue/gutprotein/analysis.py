from pathlib import Path
import pandas as pd,numpy as np,hashlib
from scipy.stats import mannwhitneyu,false_discovery_control,fisher_exact
R=Path('../..')
def save(d,f):d.to_csv(f+'.tsv',index=False,sep='\t',float_format='%.10g')
assert hashlib.sha256(Path('proteome.xlsx').read_bytes()).hexdigest()=='c4b38a309d76b6932cc8d3b67d94415bd1c97d17c8a0b588ccc7f5da3313dd56'
D=pd.read_table('all.tsv')
assert len(D)==8562 and D.author_hit.eq('+').sum()==596
d=D[D.coverage=='+'].copy()
assert len(d)==6818
d['gene']=d.symbols.apply(lambda x:next(iter(set(x.split(';')))) if isinstance(x,str) and len(set(x.split(';')))==1 else None)
d=d.dropna(subset=['gene']).copy()
d['ratio']=pd.to_numeric(d.ratio)
d['log2']=np.log2(d.ratio)
d['neglog_p']=pd.to_numeric(d.neglog_p)
d['up']=d.log2.gt(0)&d.author_hit.eq('+')
d['down']=d.log2.lt(0)&d.author_hit.eq('+')
a=d.groupby('gene').agg(ratio=('ratio','median'),groups=('row','size'),up=('up','all'),down=('down','all'),protein_rows=('row',lambda x:'|'.join(map(str,x))))
a['log2']=np.log2(a.ratio)
assert (a.ratio>0).all()
save(a.reset_index(),'genes')
f=pd.read_table(R/'response_endotypes/modules28/public/Module28_atlas.tsv').set_index('signature')
u=pd.read_table(R/'clinical_and_agent_studies/biology29/public/Inflammation29_genes.tsv')
assert len(f)==85
def test(gs):
 x=a[a.index.isin(gs)];y=a[~a.index.isin(gs)]
 out=dict(target=len(gs),measured=len(x),upward=(x.ratio>1).sum(),hits_up=x.up.sum(),hits_down=x.down.sum(),median=x.ratio.median(),genes='|'.join(x.index))
 if len(x)>=4:
  t=mannwhitneyu(x.log2,y.log2,alternative='two-sided',method='asymptotic')
  out.update(relative_rank=t.statistic/(len(x)*len(y)),p=t.pvalue)
 return out
z=pd.DataFrame([dict(signature=k,program=w.program_name,**test(w.genes.split('|'))) for k,w in f.iterrows()])
ok=z.p.notna()
z.loc[ok,'q']=false_discovery_control(z.loc[ok,'p'])
s=pd.DataFrame([dict(program=k,**test(g.gene.tolist())) for k,g in u.groupby('program')])
s['q']=false_discovery_control(s.p)
save(z,'screen85')
save(s,'two_signatures')
m=u.merge(a.reset_index(),how='left')
h=pd.read_table(R/'clinical_and_agent_studies/biology29/public/Inflammation29_histogenes.tsv')
for k,g in h.groupby('study'):
 m=m.merge(g[['gene','estimate','q','people']].rename(columns={v:k+'_'+v for v in ('estimate','q','people')}),how='left')
save(m,'rna_protein')
save(d[d.gene.isin(u.gene)],'linked_protein_rows')
print('assay',len(a),len(d),'tested',ok.sum())
print(z[z.signature.isin(['PF004','PF011'])].to_string(index=False))
print(s.to_string(index=False))
print(m.dropna(subset=['ratio'])[['gene','ratio','up','IBDome_estimate','IBDome_q','MSCCR_estimate','MSCCR_q']].round(4).to_string(index=False))
from scipy.stats import rankdata
# Protein ratio ranks vs. independently measured, within-visit RNA injury slopes.
rng=np.random.default_rng(3709)
con=[]
for program,g in m.dropna(subset=['ratio']).groupby('program'):
 for study in ['IBDome','MSCCR']:
  r=rankdata(g.ratio);x=rankdata(g[study+'_estimate']);n=len(g)
  r-=(n+1)/2;x-=(n+1)/2
  observed=(x*r).sum()
  rho=observed/np.linalg.norm(r)/np.linalg.norm(x)
  hits=0
  for _ in range(20):
   z=rng.permuted(np.tile(x,(10000,1)),axis=1)
   hits+=(abs(z@r)>=abs(observed)-1e-10).sum()
  con.append(dict(program=program,study=study,people=int(g[study+'_people'].min()),genes=n,rho=rho,p=(1+hits)/200001))
t=pd.DataFrame(con)
t['q']=false_discovery_control(t.p)
save(t,'concordance')
print(t)
from itertools import permutations
x=m.query("program=='S100' and not gene.isin(['S100A8','S100A9','S100A12'])").dropna(subset=['ratio'])
assert len(x)==9
r=rankdata(x.ratio)-5
null=np.array(list(permutations(r)),dtype='i1')
e=[]
for s in ['IBDome','MSCCR']:
 h=rankdata(x[s+'_estimate'])-5
 v=float(h@r)
 e.append(dict(study=s,genes=9,rho=v/60,p=np.mean(abs(null@h)>=abs(v))))
e=pd.DataFrame(e)
e['q']=false_discovery_control(e.p)
save(e,'without_S100_triad')
print(e)
