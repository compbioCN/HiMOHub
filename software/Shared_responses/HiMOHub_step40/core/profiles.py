"""Export reproducible, within-cohort coordinates for downstream reuse. Local only."""
from clinical import *
def run():
 parts=[];tab=[]
 # Preserve each coordinate and its gene-split measurements at the same donor positions.
 panels=pd.read_pickle(P/'contrast.pkl')
 for r in roster.itertuples():
  h=sc.get(r)[0][0]
  for i,j in selected:
   if (r.block,i,j)not in panels:continue
   d,s=panels[r.block,i,j]
   z0=dict(project=r.project,block=r.block,tissue=r.tissue,reference=h.reference_class.values,donor=h.donor.values,uid=h.uid.values,first=names[i],second=names[j],split=r.fold)
   for ix,l in enumerate(['T','MonoMac',r.partner]):
    parts.append(pd.DataFrame(dict(**z0,lineage=l,bias_A=d[ix,:,0],bias_B=d[ix,:,1],intensity_A=s[ix,:,0],intensity_B=s[ix,:,1])))
 pd.concat(parts).to_csv(P/'lineage_scores.tsv.gz',sep='\t',index=False)
 x,s,g,m=pd.read_pickle(B/'private/data.pkl')
 q=[]
 for a in x.itertuples():
  if not a.donors:continue
  y=g[a.project];study=[]
  for i,j in selected:
   gs=[[k for k in sc.G[z0] if k in y] for z0 in (i,j)]
   if any(len(w)<max(4,len(sc.G[k])*2/3) for w,k in zip(gs,[i,j])):continue
   X,Y=[y[w].mean(1)for w in gs]
   v=coordinates(X,Y)
   study.append(v.rename(columns={k:names[i]+' vs '+names[j]+' '+k for k in v}))
   q.append([a.project,a.diagnosis,a.site,a.n,names[i],names[j],*[r for w in [X,Y,z(X)-z(Y),z(X)+z(Y)]for r in [w.mean(),w.std(ddof=0)]],*['|'.join(w)for w in gs]])
  if study:
   table=pd.concat(study,axis=1)
   table['project']=a.project
   tab.append(table)
 T=pd.concat(tab).reset_index();assert len(T)==1521
 T.to_csv(P/'bulk_profiles.tsv.gz',sep='\t',index=False)
 save(pd.DataFrame(q,columns='project diagnosis site donors first second mean1 sd1 mean2 sd2 mean_bias sd_bias mean_intensity sd_intensity genes1 genes2'.split()),'calibration')
 print(len(T),len(pd.concat(parts)))
if __name__=='__main__':run()
