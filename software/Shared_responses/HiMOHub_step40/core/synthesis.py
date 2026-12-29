from clinical import *
def overall():
 d=pd.read_table(O/'contrast_sources.tsv')
 u=d.groupby(['split','block','source','donors','tissue','partner_type'],as_index=False).agg(bias=('bias','mean'),intensity=('intensity','mean'),pairs=('first','size'))
 u['delta']=u.intensity-u.bias
 u['compartment']=np.where(u.tissue.isin(['blood','PBMC','white blood cells']),'Blood','Other')
 save(u,'overall_per_source')
 out=[]
 for split,t in u.groupby('split'):
  for term,h in [('All',t),('Half panels',t.loc[t.pairs>=27]),*t.groupby('compartment')]:
   if len(h)<4:continue
   out.append([split,term,h.donors.sum(),h.intensity.mean(),h.bias.mean(),h.delta.gt(0).sum(),*infer(h.delta)])
 h=pd.DataFrame(out,columns='split group donors intensity bias positive sources delta low high p'.split())
 h['q']=bh(h.p);save(h,'overall');print(h.round(6).to_string(index=False))
def regional_abs():
 b=pd.read_pickle(D.parent/'blood/private/scores.pkl')
 out=[]
 for study in ['MSCCR','IBDome']:
  d=b[study+'_regional']
  def delta(x):return x-x.groupby(d.visit_key).transform('mean')
  Z=delta(pd.get_dummies(d.site,dtype=float)); U=Z.iloc[:,qr(Z.to_numpy(),pivoting=True,mode='economic')[2][:np.linalg.matrix_rank(Z)]]
  w=1/d.groupby('visit_key').site.transform('size')/d.groupby('pid').visit_key.transform('nunique')
  for i,j in selected:
   x=coordinates(d[names[i]],d[names[j]])
   rot=pd.DataFrame({'minus':(x.intensity-x.bias)/2,'plus':(x.intensity+x.bias)/2})
   a=model(delta(d.injury),delta(rot),U,d.pid,w)
   out.append([study,names[i],names[j],d.pid.nunique(),*a[0][1:],*a[1][1:]])
 h=pd.DataFrame(out,columns='study first second n minus minus_low minus_high minus_p plus plus_low plus_high plus_p'.split())
 h['p']=np.where((h.minus>0)&(h.plus>0),h[['minus_p','plus_p']].max(axis=1),1.);h['q']=bh(h.p)
 h['both_p']=h.groupby(['first','second']).p.transform('max')
 z=h.drop_duplicates(['first','second']).copy();z['both_q']=bh(z.both_p)
 h=h.merge(z[['first','second','both_q']],on=['first','second'])
 save(h,'local_magnitude');print(h.round(4).to_string(index=False))
if __name__=='__main__':overall();regional_abs()
