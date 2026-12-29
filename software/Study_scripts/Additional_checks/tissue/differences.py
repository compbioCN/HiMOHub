from geometry import *
from itertools import combinations
rows=[]
for (st,p),v in a.groupby(['panel','program']):
 for g1,g2 in combinations(organs,2):
  for k in ['E','T']:
   x,y=[v[v.tissue==g][k].values for g in (g1,g2)]
   if min(len(x),len(y))<4: continue
   z=stats.ttest_ind(x,y,equal_var=False)
   rows.append([st,p,g1,g2,k,len(x),len(y),x.mean(),y.mean(),x.mean()-y.mean(),*z.confidence_interval(),z.pvalue])
df=pd.DataFrame(rows,columns=['panel','program','tissue1','tissue2','score','n1','n2','mean1','mean2','delta','lo','hi','p'])
df['q']=stats.false_discovery_control(df.p)
save(df,'contrasts')
print(len(df))
print(df.query("score=='E' and program in ['Epithelial stress','OSM / HBEGF','S100 response','Cell cycle','Complement / ECM','Chitinases'] and tissue1=='Gut' and tissue2=='Skin'").round(5).to_string(index=False))
