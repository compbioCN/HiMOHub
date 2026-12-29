from components import *
IL=programs['IL1R2 response']
pair=('C1QB','C1QC')
assert set(pair).issubset(IL)
sub.update({'C1QB and C1QC':pair,'IL1R2 panel without C1QB and C1QC':tuple(v for v in IL if v not in pair),'IL1R2 panel':IL})
contrasts=list(sub)[-3:]
export(pd.DataFrame([[k,'|'.join(sub[k])] for k in contrasts],columns=['panel','genes']),'Link_definitions')
aux=get_meta().query("group in ['lesion','disease','external','reference']")
q=pd.concat([measure(m,contrasts,['Fibroblast'])for m in aux.itertuples()]).merge(aux.drop(columns='path'),on='key')
u=q.groupby(['study','src','tissue','unit_type','group','unit','a','b','kind','model'],as_index=False)[['near','far','gap']].mean()
export(u,'Link_units',True)
out=u[u.a=='IL1R2 panel'].copy()
key=['study','src','tissue','unit_type','group','unit']
v=u.pivot(index=key,columns='a',values='gap').reset_index()
out=v[key].copy();out['gap']=v['IL1R2 panel']-v[contrasts[1]];out['a']='Full minus reduced';out['b']='Fibroblast';out['kind']='Component';out['model']='Adjusted'
u=pd.concat([u,out],ignore_index=True)
s=summarize(u.query("group in ['lesion','disease']"),['tissue'])
h=summarize(u.query("group in ['lesion','disease']"),['study'])
ex=summarize(u.query("group=='external'"),['tissue'])
r=common(s)
for k,z in [('Sites',s),('External',ex),('Sources',h),('Recurrent',r)]:
    export(z,'Link_'+k);print(z[z.a=='C1QB and C1QC'].to_string(index=False))
