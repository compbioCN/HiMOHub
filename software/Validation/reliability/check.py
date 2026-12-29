"""Additional checks, only on aggregate tables, unweighted sources."""
from stats55 import *
from itertools import product
m,a,h,t=orig()
cal=np.nanmean(h[:,:,:,:2,:],0)
w=match(cal)
good=(w.min(-1)>0).sum(1)
assert sum(good==3)==49
b=pd.read_table(D/'all_pairs.tsv')
ref=pd.read_table(D/'replication.tsv')
z=a.copy()
for key in ('intensity','bias'):
 r=ref[ref.metric==key].set_index(['label_1','label_2']).loc[list(map(tuple,a.values))]
 np.testing.assert_allclose(r.r_test,b['raw_'+key],atol=1e-7)
 z[key]=r.q_joint.values<.05
for sel in [np.ones(54,bool),b['precision_within_0.1'],(good==3)]:
 print('Replication:',z[sel].iloc[:,2:].sum().to_dict(),sum(sel))
d=[]
for name,mask in [('All',np.ones(len(w),bool)),('All roles positive',good==3),('Similar precision',b['precision_within_0.1'].values)]:
 for typ,arr in [('Original',t[:,:,:,2,:]),('Matched',t[:,:,:,2,:]*w)]:
  v=bystudy(arr[:,mask].mean(axis=2));x=v[:,0]-v[:,1]
  p=np.mean(abs(np.array(list(product([-1.,1.],repeat=13)))@x)>=abs(sum(x))-1e-9)
  d.append([name,typ,sum(mask),sum(z[mask].intensity),sum(z[mask].bias),*v.mean(0),x.mean(),*stats.ttest_1samp(x,0).confidence_interval(),p])
out=pd.DataFrame(d,columns='subset method pairs original_joint_hits original_bias_hits joint bias delta lo hi p'.split())
out['q']=bh(out.p,6)
save(out,'subsets')
print(out.round(4).to_string(index=False))
