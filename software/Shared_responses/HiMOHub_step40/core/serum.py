from clinical import *
def run():
 G,p,h,cov,alias=pd.read_pickle(D.parent/'blood/private/scores.pkl')['serum']
 t,x,*_=pd.read_pickle(D.parent/'blood/private/bulk.pkl')
 t=t[t.pid.isin(G.index)&t['4E-BP1'].notna()]
 t=t[t.visit==t.groupby('pid').visit.transform('min')]
 ids=['PF004','PF001'];panel={}
 targets=pd.read_table(D.parent/'blood/public/estimates.tsv').query("family=='serum' and outcome=='Activity'")
 cover=pd.read_table(D.parent/'blood/public/coverage.tsv').query('panel=="IBDome and MSCCR"').set_index('program')
 for i in ids:
  panel[i]=targets[targets.program.eq(names[i])].protein.to_list()
 assert list(map(len,panel.values()))==[3,5] and all(p[panel[i]].notna().all().all()for i in ids)
 serum=[z(p[panel[i]].rank()).mean(1)for i in ids]
 scs=coordinates(*serum)
 scores=set(alias.get(k,k)for c in panel.values()for k in c)
 out=[];genes=[]
 for version in ['Original','Remove serum targets']:
  bulk=[]
  for i in ids:
   gl=[k for k in cover.loc[names[i],'genes'].split('|')if version=='Original' or k not in scores]
   genes.append([version,names[i],'|'.join(panel[i]),'|'.join(gl)])
   a=z(x[gl]).mean(axis=1,skipna=False).loc[t.index].groupby([t.pid,t.site]).mean().groupby(level=0).mean().loc[G.index]
   if version=='Original':np.testing.assert_allclose(z(a),z(G[names[i]]),atol=1e-6)
   bulk.append(a)
  b=coordinates(*bulk)
  for use,c in [('Demography and site',cov),('Add injury',cov.join(z(h.injury.rank())))]:
   for outcome in scs:
    for r in model(scs[outcome],b,c):out.append([version,use,outcome,len(b),*r])
 save(pd.DataFrame(genes,columns='version program proteins genes'.split()),'serum_panels')
 a=pd.DataFrame(out,columns='version covariates serum n gut beta low high p'.split());a['q']=bh(a.p)
 save(a,'serum_coordinates');print(a[a.covariates.eq('Add injury')].round(4).to_string(index=False))
if __name__=='__main__':run()
