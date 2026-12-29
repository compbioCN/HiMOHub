from clinical import *
def sources():
 d=pd.read_table(O/'contrast_sources.tsv')
 assert not any(d[d.split=='Held out'].block.str.startswith('sc_ebfe4'))
 u=d[~d.block.str.startswith('sc_ebfe4')]
 h=u.groupby(['split','source']).apply(lambda t:t.intensity.mean()-t.bias.mean(),include_groups=False)
 print('Excluding smaller lung study',infer(h.loc['Discovery']))
 q=pd.read_table(O/'paired_replication.tsv')
 for metric in ['intensity','bias']:
  z=[]
  for (i,j),t in u.groupby(['first','second']):
   a,b=[infer(t[t.split==s][metric])for s in ['Discovery','Held out']]
   z.append([i,j,metric,a[0],a[1],b[0],b[1],max(a[-1],b[-1])if min(a[1],b[1])>0 else 1])
  t=pd.DataFrame(z,columns='first second metric train_sources train_r test_sources test_r p'.split())
  t['q']=st.false_discovery_control(np.r_[t.p.fillna(1),1])[:-1]
  print(metric,'replicated',sum(t.q<.05))
  save(t,'collapsed_'+metric)
def blood():
 b=pd.read_pickle(D.parent/'blood/private/scores.pkl');key='MSCCR'
 oldgut,oldblood,dose,cov=b[key]
 _,_,m,y,B=pd.read_pickle(D.parent/'blood/private/bulk.pkl')
 coverage=pd.read_table(D.parent/'blood/public/coverage.tsv')
 ref=m.groupby('pid').nancy.transform('count').eq(0)
 use=[m.index[ref],B.index[B.index.isin(m.loc[ref,'pid'])]]
 tests=[]
 for how in ['MSCCR original','GSE100833 genes']:
  g=coverage[coverage.panel.eq('IBDome and MSCCR' if how=='MSCCR original' else 'GSE100833')].set_index('program')
  groups={names[k]:g.loc[names[k],'genes'].split('|')for k in set(sum([list(t)for t in selected],[]))}
  out=[]
  for w,r in zip([y,B],use):
   q=(w-w.loc[r].mean())/w.loc[r].std(ddof=0)
   out.append(pd.DataFrame({a:q[gl].mean(1,skipna=False) for a,gl in groups.items()}))
  mask=m.nancy.notna()&m.pid.isin(oldgut.index)
  gut=out[0].loc[mask].groupby([m.pid,m.site]).mean().groupby(level=0).mean().loc[oldgut.index]
  blood=out[1].loc[oldgut.index]
  for i,j in selected:
   a,c=[coordinates(t[names[i]],t[names[j]])for t in [gut,blood]]
   for label in a:
    r=model(c[label],a,cov.join(z(dose).rename('injury')))[list(a).index(label)]
    tests.append([how,names[i],names[j],len(groups[names[i]]),len(groups[names[j]]),*r])
 h=pd.DataFrame(tests,columns='definition first second n_genes1 n_genes2 metric beta low high p'.split())
 np.testing.assert_allclose(h.beta[:8],pd.read_table(O/'paired_blood.tsv').beta[:8],atol=1e-6)
 h['q']=bh(h.p);save(h,'matched_gene_panels')
 print(h[h.second.eq('Vascular response')].round(5))
if __name__=='__main__':sources();blood()
