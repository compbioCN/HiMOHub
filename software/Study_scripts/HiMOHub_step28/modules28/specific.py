from screen import *
d,xx,V=pd.read_pickle(P/'calc.pkl')
z,y=select(xx,d)
t=read(O/'Module28_screen.tsv')
pieces=[]
agg=[]
edges=['T_MonoMac','T_partner','MonoMac_partner']
for key,sub in y.groupby(['project','tissue','partner']):
 codes=sub.code.tolist()
 v=np.stack([V[key+(p,)] for p in codes])
 cmat=v.mean(-1)
 scores=[]
 for i,j in [(0,1),(0,2),(1,2)]:
  m=cmat[:,i]@cmat[:,j].T;scores.append((m+m.T)/2)
 m=np.stack(scores,axis=-1)
 same=sub[edges].values
 m[np.arange(len(sub)),np.arange(len(sub)),:]=same
 for k,code in enumerate(codes):
  sel=[j for j,p in enumerate(codes) if not set(G[code]).intersection(G[p])]
  if len(sel)<5:continue
  bg=m[k,sel].mean(0);delta=same[k]-bg
  row=sub.iloc[k].to_dict()
  pieces.append({**row,'other_programs':len(sel),'cross_r':bg.mean(),'delta':delta.mean(),**{f'specific_{e}':u for e,u in zip(edges,delta)}})
 if {'PF001','PF004'}.issubset(codes):
  i=codes.index('PF001');j=codes.index('PF004')
  avg=(same[i]+same[j])/2;diff=avg-m[i,j]
  row=sub.iloc[0].to_dict()
  agg.append({k:row[k] for k in ['source','project','tissue','partner','kind','fold','n']}|{'IFN':same[j].mean(),'Early':same[i].mean(),'cross_r':m[i,j].mean(),'within':avg.mean(),'difference':diff.mean()}|dict(zip(edges,diff)))
a=pd.DataFrame(pieces)
save(a,'specificity')
res=[]
for fold in ['Discovery','Held out']:
 r=[]
 for code,o in a[a.fold.eq(fold)].groupby('code'):
  if len(o)<(5 if fold=='Discovery' else 4):continue
  x,l,h,p=calc(o.delta);w=[calc(o[f'specific_{k}']) for k in edges];mp=max(j[3] for j in w) if min(j[0] for j in w)>0 else 1.
  r.append(dict(fold=fold,code=code,program=o.program.iloc[0],sources=len(o),n=o.n.sum(),within=o.mean_r.mean(),cross_r=o.cross_r.mean(),delta=x,lower=l,upper=h,p=p,weakest=mp))
 r=pd.DataFrame(r);r['q']=bh(r.p);r['weakest_q']=bh(r.weakest)
 res.append(r)
 print(r.sort_values('p').round(4).head(12).to_string(index=False))
save(pd.concat(res),'specific')
a=pd.DataFrame(agg);save(a,'compare')
out=[]
for k,o in a.groupby('fold'):
 if len(o)<4:continue
 for subset,S in [('All',o),('Immune',o[o.kind=='Immune']),('Structural',o[o.kind=='Structural'])]:
  for item in ['IFN','Early','cross_r','within','difference']+edges:
   r,l,h,p=calc(S[item]);out.append(dict(fold=k,kind=subset,measure=item,n=S.n.sum(),sources=len(S),mean=r,lower=l,upper=h,p=p))
g=pd.DataFrame(out);g['q']=g.groupby('fold').p.transform(bh);print(g.query("kind=='All'").round(4).to_string(index=False));save(g,'two_axes')
