from longitudinal import *
from itertools import combinations
G=pd.read_table(O/f'{prefix}genes.tsv').drop_duplicates('panel').set_index('panel').genes.str.split('|',regex=False).to_dict()
if full:
 from biology29.base import G as V29
 G.update(V29)
def counts(file,keep):
 with gzip.open(file,'rt') as f:
  head=next(csv.reader([next(f)],delimiter=' '))
  lib=np.zeros(len(head));d={}
  for line in f:
   name,data=line.split(' ',1)
   v=np.fromstring(data,sep=' ')
   assert len(v)==len(head) and v.min()>=0
   k=name.strip('"')
   lib+=v
   if k in keep:d[keep[k]]=v
 assert len(d)==len(keep) and lib.min()>0 and len(head)==len(set(head))
 return np.log2(pd.DataFrame(d,index=head).div(lib,axis=0)*1e6+1)
def profiles():
 t,x,m,y,u=pd.read_pickle(V/'clinical28/private/inputs.pkl')
 xx=pd.read_pickle(R/'cellular_landscape/phenotype/private/IBD.pkl')[1].loc[t.index]
 s=pd.read_pickle(V/'clinical28/private/models.pkl')['Full'][0].dropna(subset=['nancy','Blood','Marker']).copy()
 en=pd.read_table(R/'reference_atlas/core/ensembl.tsv').drop_duplicates('gene',keep=False).set_index('gene').id
 keep={en[k]:k for g in G.values() for k in g}
 assert len(keep)==(57 if full else 32)
 ref=m.groupby('pid').nancy.transform('count').eq(0)
 for name,path in [('T','GSE193677_MSCCR_Biopsy_counts.txt.gz'),('B','GSE186507_MSCCR_Blood_counts.txt.gz')]:
  a=counts(V/'clinical28/private'/path,keep)
  if name=='B':
   a.index=a.index.str.extract(r'^MSCCR_reGRID_([0-9]+)$',expand=False)
   assert a.index.is_unique
   a=a.loc[u.index];refi=a.index.isin(m.loc[ref,'pid']);np.testing.assert_allclose(a[u.columns],u)
  else:
   a=a.loc[m.index];refi=ref
   np.testing.assert_allclose(a[u.columns],y[u.columns])
  for lab,g in G.items():
   Q=z(a[g],refi).mean(axis=1,skipna=False)
   s[name+lab]=Q.loc[s.index] if name=='T' else s.pid.map(Q)
   t[lab]=z(xx[g],t.index).mean(axis=1,skipna=False)
 assert s['TA8/A9'].corr(s.Marker)>.999999 and s['BA8/A9'].corr(s.Blood)>.999999
 assert s.groupby('pid').dx.nunique().max()==1 and s.groupby('pid').endoremiss.nunique().max()==1
 s=s[s.groupby('pid').site.transform('size').eq(s.groupby('pid').site.transform('nunique'))].copy()
 s=s[s.groupby('pid').site.transform('size')>1].copy()
 s['case']=s.nancy.ge(2)
 assert s[['T'+x for x in G]+['B'+x for x in G]].notna().all().all()
 pd.to_pickle((t,s),P/'profiles.pkl')
def calc(s,style):
 # Target one region sampled uniformly per participant. Enumerate all legal other-region choices.
 rows=[]
 for pid,g in s.groupby('pid'):
  n=len(g)
  for j in range(n):
   for k in range(n):
    if j==k:continue
    r=g.iloc[j]
    d={'pid':pid,'site':r.site,'dx':r.dx,'n':n,'weight':1/(n*(n-1))}
    if style=='Any region':
     d.update(case=g['case'].any(),site='All',dx='All')
    else:d.update(case=r['case'])
    for lab in G:
     values=g['T'+lab].values
     d[lab+' Blood']=r['B'+lab]
     if style=='Any region':
      d[lab+' One']=values[j];d[lab+' Two']=max(values[j],values[k])
     else:
      d[lab+' Local']=values[j]; d[lab+' Other']=values[k]
      if style=='Third region':d[lab+' Two others']=max(np.delete(values,j))
    rows.append(d)
 a=pd.DataFrame(rows)
 assert np.allclose(a.groupby('pid').weight.sum(),1)
 i,names=pd.factorize(a.pid)
 p=a['case'].values;n=len(names)
 ii=i[p];jj=i[~p]
 g0=pd.factorize(a.site+' '+a.dx)[0]
 mask=(g0[p,None]==g0[None,~p])&(ii[:,None]!=jj[None,:])
 w=mask*a.weight.values[p,None]*a.weight.values[None,~p]
 def sumw(M):
  # Total and leave-one-participant-out sums without treating slots as independent.
  out=M.sum()
  return np.r_[out,out-np.bincount(ii,M.sum(1),n)-np.bincount(jj,M.sum(0),n)]
 den=sumw(w)
 assert (den>0).all()
 def auc(col):
  v=a[col].values
  return sumw((np.sign(v[p,None]-v[None,~p])+1)*.5*w)/den
 support=len(set(ii[w.sum(1)>0])|set(jj[w.sum(0)>0]))
 return (n,support,len(s),int(s['case'].sum()),s[s['case']].pid.nunique()),auc
def estimate(a):
 mu=a[0];se=np.sqrt((len(a)-2)*a[1:].var());r=1.95996398454*se
 return [mu,mu-r,mu+r,stats.norm.sf(np.abs(mu/se))*2]
def compare(s):
 out=[];scores=[];summary=[]
 for scope,u in [('All',s),('Remission',s[s.endoremiss.eq(1)])]:
  for style in ['Any region','Target region','Third region']:
   f=u if style!='Third region' else u[u.groupby('pid').pid.transform('size')==3]
   ns,auc=calc(f,style)
   meta=[scope,style,*ns];summaries={}
   if style=='Any region':pairs=[('Two','One'),('Two','Blood')]
   elif style=='Target region':pairs=[('Local','Other'),('Local','Blood'),('Other','Blood')]
   else:pairs=[('Two others','Other'),('Local','Two others')]
   for lab in G:
    a={k:auc(lab+' '+k)for k in sorted(set(sum(pairs,())))}
    for k,v in a.items():scores.append([*meta,lab,k,*estimate(v)[:3]])
    for l,r in pairs:out.append([*meta,lab,l,r,a[l][0],a[r][0],*estimate(a[l]-a[r])])
    if style=='Target region':summaries[lab]=a['Local']-a['Other']
   if summaries:
    for k in ['S100','A8/A9']:
     m=summaries[k];b=summaries['IFN']
     summary.append([*meta,k,'IFN',m[0],b[0],*estimate(m-b)])
 info='scope target people comparable_people regions active_regions active_people '
 for key,rows,cols in [('regions',scores,'panel score auc lo hi'),('sampling',out,'panel left right left_auc right_auc difference lo hi p'),('locality',summary,'panel reference gap gap_ifn difference lo hi p')]:
  d=pd.DataFrame(rows,columns=(info+cols).split())
  if 'p' in d:d['q']=stats.false_discovery_control(d.p)
  save(d,key)
if __name__=='__main__':
 profiles()
 t,s=pd.read_pickle(P/'profiles.pkl')
 compare(s)
