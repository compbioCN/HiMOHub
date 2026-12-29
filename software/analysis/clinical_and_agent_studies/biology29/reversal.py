"""Test opposite signs in each organ, with both possible directions."""
from base import *
from itertools import combinations
def run():
 q=out('epithelial')
 rows=[]
 for a,b in combinations(['Intestine','Airway or lung','Skin'],2):
  for g,d in q.groupby('gene'):
   l=d[d.group==a];r=d[d.group==b]
   assert min(len(l),len(r))>=3
   s=avg(l['diff']);t=avg(r['diff'])
   p=max(s['p'],t['p']) if s['estimate']*t['estimate']<0 else 1.
   z=st.ttest_ind(l["diff"],r["diff"],equal_var=False)
   rows.append(dict(gene=g,program=d.program.iloc[0],first=a,second=b,n1=len(l),n2=len(r),sources_first_positive=(l['diff']>0).sum(),sources_second_positive=(r['diff']>0).sum(),**{'first_'+k:v for k,v in s.items()},**{'second_'+k:v for k,v in t.items()},p=p,delta=s['estimate']-t['estimate'],lo=z.confidence_interval().low,hi=z.confidence_interval().high,p_delta=z.pvalue))
 r=release(bh(bh(pd.DataFrame(rows)),'p_delta','q_delta'),'reversal')
 print(r[r.q<.05].to_string(index=False))
if __name__=='__main__':run()
