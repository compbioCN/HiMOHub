from screen import *
def getsub():
 r=read(O/'Module28_roster.tsv').query('fold!="Set aside"')
 reg=[]
 for row in r.itertuples():
  u,h=get(row)
  reg.append(u[0].drop(columns=['n','unit_row','mapped','lineage']).reset_index(drop=True))
 reg=pd.concat(reg,ignore_index=True);assert len(reg)==1336
 q=read(F/'all_rows_cluster.tsv.gz')
 q=q[q.uid.isin(reg.uid)&q.lineage.isin(['T','MonoMac'])]
 assert not q.duplicated(['uid','cluster']).any()
 q=q[(q.n>=10)&(q.mapped>=5000)].merge(reg,on=['uid','unit'],validate='m:1')
 a=q[q.lineage.eq('T')][['uid','cluster','fold','block']].merge(q[q.lineage.eq('MonoMac')][['uid','cluster']],on='uid')
 b=a.groupby(['cluster_x','cluster_y','fold','block']).uid.size().reset_index(name='n').query('n>=8')
 a=b.groupby(['cluster_x','cluster_y','fold']).n.agg(['sum','size']).unstack(fill_value=0).sort_values(('size','Held out'),ascending=False)
 print(a.head(18).to_string(),flush=True)
 q=q[q.groupby(['block','cluster']).uid.transform('size')>=8].reset_index(drop=True)
 g=sorted(set(G['PF001']+G['PF004']));ids=pd.Index(read(A/'cells/genes.tsv').gene).get_indexer(g)
 assert ids.min()>=0
 meas=load_npz(A/'cells/measured.npz').tocsr()[:,ids];units=read(M/'units.tsv')
 val=np.full((len(q),len(ids)),np.nan)
 def task(item):
  k,h=item
  valid=meas[units.index[units.unit.eq(k)][0]].toarray().ravel().astype(bool)
  X=load_npz(N/'pseudobulk'/f'{k}.npz')[h.unit_row.values]
  np.testing.assert_allclose(X.sum(1).A1,h.mapped)
  val[np.ix_(h.index,valid)]=np.log2(1+X[:,ids[valid]].toarray()*1e6/h.mapped.values[:,None])
 with ThreadPoolExecutor(5) as pool:list(pool.map(task,q.groupby('unit')))
 pd.to_pickle((q,val,g),P/'subcounts.pkl')
if __name__=='__main__':getsub()
