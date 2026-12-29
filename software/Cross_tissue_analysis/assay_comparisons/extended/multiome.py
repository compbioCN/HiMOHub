"""Nearest annotated promoter for each measured peak."""
from peaks import loadref,collections,np
import re
import scipy.sparse as sp
def collapse(peaks,X):
 ref,idx=ref38;blocks=collections.defaultdict(list)
 for i,k in enumerate(peaks):
  chr0,a,b=re.split('[:-]',k);blocks[chr0].append((i,int(a),int(b)))
 rr=[];cc=[]
 for chrom,vals in blocks.items():
  if chrom not in idx:continue
  ids,centers=idx[chrom];nums,start,end=np.array(vals).T
  # Assign each peak by its midpoint to the nearest coding-gene TSS within 1 kb.
  mid=(start+end-1)//2;l=np.searchsorted(centers,mid);lo=np.maximum(l-1,0);hi=np.minimum(l,len(ids)-1)
  i=np.where(abs(mid-centers[lo])<=abs(mid-centers[hi]),lo,hi)
  ok=abs(mid-centers[i])<=1000
  rr.extend(nums[ok]);cc.extend(ids[i[ok]])
 W=sp.csr_matrix((np.ones(len(rr),int),(rr,cc)),shape=(len(peaks),len(ref)))
 return X@W,np.asarray(W.sum(0)).ravel()
ref38=loadref(38);gen=np.array([r['symbol']for r in ref38[0]])
