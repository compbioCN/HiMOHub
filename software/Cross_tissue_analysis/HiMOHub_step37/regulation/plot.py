import os
from shared import *
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
for s in ('ARIAL','ARIALBD'):
 f=os.environ['ARIAL_DIR']+'/'+s+'.TTF'
 assert Path(f).exists()
 fm.fontManager.addfont(f)
mpl.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'font.size':9,'axes.labelsize':10,'font.weight':'normal','axes.linewidth':.8,'axes.spines.top':False,'axes.spines.right':False,'xtick.major.size':3,'ytick.major.size':3})
for w in ('normal','bold'):
 assert 'arial' in fm.findfont(fm.FontProperties(family='Arial',weight=w),fallback_to_default=False).lower()
fig=plt.figure(figsize=(7.1,5.86))
p=['#276D9F','#EA945A','#726BAE','#60A897']
for c,x,y in [('A',.002,.993),('B',.453,.993),('C',.002,.483),('D',.508,.483)]:fig.text(x,y,c,weight='bold',size=14,va='top')
s=read('atac_scores.tsv');s=s[s.job.str.contains('243917')]
a=fig.add_axes([.098,.620,.333,.277])
for i,k in enumerate(core):
 b=s[s.job.str.endswith('Tcell')].set_index('donor')[k]
 c=s[s.job.str.endswith('myeloid')].set_index('donor')[k]
 assert b.index.equals(c.index)
 for j,(b0,c0) in enumerate(zip(b,c)):
  a.plot([3*i,3*i+1],[b0,c0],color=p[i],lw=.85,marker='o',ms=3,alpha=.83)
 a.text(3*i+.5,1.15,['IFN response','S100 response'][i],transform=a.get_xaxis_transform(),weight='bold',ha='center',size=10)
 q=read('lineage_effect.tsv').query("comparator=='Tcell' & signature==@k").q.iloc[0]
 a.text(3*i+.5,1.043,'q = %.4f'%q,transform=a.get_xaxis_transform(),ha='center')
a.set(xlim=(-.52,4.52),xticks=[0,1,3,4],xticklabels=['T','Myeloid','T','Myeloid'],ylabel='Promoter accessibility (percentile)')
a.text(.50,-.195,'Paired synovial samples (n = 10)',ha='center',transform=a.transAxes,size=10)
a=fig.add_axes([.629,.620,.266,.277])
L=read('lineage_effect.tsv').query("signature=='interaction'").sort_values('estimate')
lab=dict(Tcell='T',Bcell='B',NK='NK',plasma='Plasma',endothelial='Endothelial',fibroblast='Fibroblast')
a.text(.27,1.15,'Myeloid vs. other lineages',ha='center',transform=a.transAxes,size=10,weight='bold')
a.text(1.188,1.15,'q',style='italic',ha='center',transform=a.transAxes,size=10)
for j,r in enumerate(L.itertuples()):
 a.plot([r.lo,r.hi],[j,j],color=p[2],lw=1.6)
 a.scatter(r.estimate,j,c=p[2],s=24)
 a.text(1.188,j,'%.4f'%r.q,va='center',ha='center',transform=a.get_yaxis_transform())
a.set(yticks=range(len(L)),yticklabels=[f'{lab[r.comparator]} ({r.n})' for r in L.itertuples()],xlim=(0,36),ylim=(-.6,5.6),xticks=[0,10,20,30],xlabel='S100 minus IFN (percentile points)')
a=fig.add_axes([.125,.103,.244,.298])
t=read('interaction_candidates.tsv').query("variant=='chr11:116189630:G:A' & term=='ses_inflamed'").sort_values('gene',ascending=False)
a.text(.52,1.158,'Ileal enterocytes',ha='center',transform=a.transAxes,size=10,weight='bold')
a.text(.52,1.045,'chr11:116189630:G:A × inflammation',ha='center',transform=a.transAxes)
a.text(1.23,1.045,'q',style='italic',ha='center',transform=a.transAxes,size=10)
for i,r in enumerate(t.itertuples()):
 a.plot([r.effect-1.96*r.se,r.effect+1.96*r.se],[i,i],c=p[3],lw=1.8)
 a.scatter(r.effect,i,s=26,c=p[3])
 a.text(1.23,i,'%.4f'%r.q,ha='center',va='center',transform=a.get_yaxis_transform())
a.axvline(0,ls=':',c='k',lw=.8)
a.set(yticks=range(3),yticklabels=t.gene,ylim=(-.53,2.53),xlim=(-1.68,.1),xticks=[-1.5,-1,-.5,0],xlabel='Interaction coefficient')
for z in a.get_yticklabels():z.set_fontstyle('italic')
a=fig.add_axes([.649,.103,.297,.298])
z=read('coloc_candidates.tsv').query("strict_support==1")
d=z.groupby(['gene','trait']).h4.max().unstack().reindex(columns=['IBD','CD','UC'])
d=d.loc[d.max(axis=1).sort_values().index]
for j,g in enumerate(d.index):
 for k,t in enumerate(d.columns):
  h=d.loc[g,t]
  if not pd.isna(h):a.scatter(h,j+(k-1)*.19,c=p[k],s=25,marker=['o','^','s'][k])
for k,t in enumerate(d.columns):
 a.scatter([],[],c=p[k],s=25,label=t,marker=['o','^','s'][k])
a.set(yticks=range(7),yticklabels=d.index,ylim=(-.55,6.55),xlim=(.79,1.01),xticks=[.8,.85,.9,.95,1],xlabel='Maximum posterior probability (H4)')
for z in a.get_yticklabels():z.set_fontstyle('italic')
a.legend(loc='lower center',bbox_to_anchor=(.46,.98),ncol=3,handletextpad=.2,columnspacing=.5,frameon=False,borderpad=0)
a.text(.46,1.158,'IBD risk colocalization',ha='center',transform=a.transAxes,size=10,weight='bold')
fig.savefig('Regulation.pdf')
fig.savefig('Regulation.png',dpi=200)
fig.savefig('small.png',dpi=110)
