from learn import *
keys,W,_,_,_=pd.read_pickle(P/'training.pkl')
assert keys==f and np.max(abs(W.sum(0)))<1e-8
labels=['IFN bias','Early response bias','Cytotoxic bias','EEF1G / NME2 bias']
def valid(ok):
 ww=W[ok];return ((ww-ww.mean(0))**2).sum(0)>=.60
def assess():
 save(pd.DataFrame({'signature':f,'program':[names[k]for k in f],**dict(zip(labels,W.T))}),'weights')
 rows=[];proj={};coverage=[]
 for u in roster.itertuples():
  for design in ['All','Cases','Controls']:
   if (u.block,design)not in scores:continue
   a,ok=getblock(u.block,design,True)
   z=projected(a,ok,W);ix=valid(ok)
   e=edges(z)
   for j,name in enumerate(labels):
    coverage.append([u.block,u.fold,design,name,ok.sum(),ix[j]])
    if not ix[j]:continue
    proj[u.block,design,name]=z[:,:,j,:]
    single=edges(a[:,:,np.abs(W[:,j]).argmax():np.abs(W[:,j]).argmax()+1,:])[:,0]
    # Precision not weighted by the number of donors or cells.
    rows.append([u.block,u.source,u.tissue,u.partner,u.kind,u.fold,design,name,a.shape[1],*e[:,j],e[1:,j].mean(),e[:,j].mean(),single.mean(),e[:,j].mean()-single.mean()])
 save(pd.DataFrame(coverage,columns='block split design axis measured valid'.split()),'support')
 pd.to_pickle(proj,P/'projected.pkl')
 d=save(pd.DataFrame(rows,columns='block source tissue partner kind split design axis donors T_M T_partner M_partner transfer average lead gain'.split()),'coordination_per_source')
 z=[]
 for (split,design,name),t in d.groupby(['split','design','axis']):
  for metric in ['average','T_M','transfer','T_partner','M_partner','gain']:
   z.append([split,design,name,metric,t.donors.sum(),(t[metric]>0).sum(),*infer(t[metric])])
 q=pd.DataFrame(z,columns='split design axis metric donors positive sources r low high p'.split())
 q.loc[q.split=='Discovery',['p','low','high']]=np.nan
 q['q']=q.groupby('design').p.transform(bh)
 save(q,'coordination')
 print(q[(q.split=='Held out')&(q.design=='All')].round(5).to_string(index=False))
 print(q[(q.metric=='average')&(q.design!='All')].round(3).to_string(index=False))
 print(d.query('split=="Held out" and design=="All"').pivot(index='source',columns='axis',values='average').round(3))
if __name__=='__main__':assess()
