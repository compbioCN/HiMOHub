import os
"""Draw supplementary panels from the aggregate results of the published analyses."""
from pathlib import Path
import os
D=Path(__file__).resolve().parent
os.chdir(D)
os.environ['MPLCONFIGDIR']=str(D/'.mpl')
J=D.parents[1]/'HiMOHub_step37'
import matplotlib as mpl
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import pandas as pd
import numpy as np
import fitz
def read(t):return pd.read_csv(J/(t+'.tsv'),sep='\t')
for file in ('ARIAL.TTF','ARIALBD.TTF'):fm.fontManager.addfont(os.environ['ARIAL_DIR']+'/'+file)
for weight in ('normal','bold'):
 print(fm.findfont(fm.FontProperties(family='Arial',weight=weight),fallback_to_default=False))
mpl.rcParams.update({'font.family':'Arial','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':10,'axes.linewidth':.7,'lines.linewidth':1.25,'ytick.major.size':2,'xtick.major.size':2})
red,blue,teal,purple='#E05F48','#276D9F','#60A897','#726BAE'
cmap=LinearSegmentedColormap.from_list('study',[blue,'#8AB6D6','white','#F5BC6E',red])
colors={'IPF':purple,'fHP':teal}; shape={'IPF':'o','fHP':'s'}
def axes(x,y,w,h):return fig.add_axes([x/180,1-(y+h)/H,w/180,h/H])
def label(x,y,t,**kwargs):return fig.text(x/180,1-y/H,t,va='center',**kwargs)
def title(x,y,t):return label(x,y,t,ha='center',fontsize=10,weight='bold')
def tag(x,t):return label(x,4,t,fontsize=14,weight='bold')
def output(n):
 name='SupFig'+str(n)
 fig.savefig(name+'.pdf')
 doc=fitz.open(name+'.pdf');page=doc[0]
 print(page.rect,page.get_fonts())
 assert all('Arial' in f[3] for f in page.get_fonts())
 spans=[s for b in page.get_text('dict')['blocks']for l in b.get('lines',[]) for s in l['spans']]
 assert min(s['size']for s in spans)>=8.99 and all(s['color']==0 for s in spans)
 page.get_pixmap(matrix=fitz.Matrix(2,2)).save(name+'.png')
 plt.close(fig)
def fmt(v):return '<0.001' if v<.001 else f'{v:.3f}' if v<.0495 or v>=.05 else f'{v:.4f}'
def forest(ax,nn):
 ax.set_ylim(nn-.5,-.5)
 ax.axvline(0,color='black',linestyle=':',lw=.75)
 ax.spines['left'].set_visible(False)
 ax.tick_params(axis='y',length=0,pad=3)
 ax.set_xlabel('Mean difference (log2 intensity)')
def dot(ax,y,t,disease,filled=True):
 c=colors[disease]
 ax.errorbar(t.effect,y,xerr=[[t.effect-t.lo],[t.hi-t.effect]],fmt=shape[disease],color=c,mfc=c if filled else 'white',ms=4.5,capsize=1.5,mew=.85,lw=1.15)
p=read('jointprotein/programs').sort_values(['program','group']).copy()
p.to_csv('plot_23A.tsv',sep='\t',index=False)
genes=p.query('program=="S100"').iloc[0].genes.split('|')
z=read('jointprotein/lung_IFN_S100')
z=z[z.gene.isin(genes)].drop(columns=['blood_q','blood_sign'])
gg=z.groupby('gene').effect.mean().sort_values(ascending=False).index
assert len(z)==24 and len(gg)==12
z['row']=z.gene.map({g:i+1 for i,g in enumerate(gg)})
z=z.sort_values(['row','diagnosis'])
z.to_csv('plot_23B.tsv',sep='\t',index=False)
H=106;fig=plt.figure(figsize=(180/25.4,H/25.4))
tag(1,'A');tag(85,'B')
title(42,4,'Lung protein programs');title(136,4,'S100 program proteins')
a=axes(26,17,43,62)
forest(a,4)
a.set_xlim(-1.2,.2)
a.set_xticks([-1.2,-.8,-.4,0])
a.set_yticks(range(4),[f'{r.program}   {r.group}' for r in p.itertuples()])
a.axhline(1.5,lw=.4,color='black')
label(76,13,'q',ha='center',style='italic')
for i,r in enumerate(p.itertuples()):
 dot(a,i,r,r.group,r.q<.05)
 a.text(1.16,i,fmt(r.q),transform=a.get_yaxis_transform(),va='center',ha='center')
b=axes(106,11,72,81)
forest(b,12)
b.set_xlim(-3.6,2.8);b.set_xticks([-3,-2,-1,0,1,2])
b.set_yticks(np.arange(12),gg)
for t in z.itertuples():dot(b,t.row-1+(-.17 if t.diagnosis=='IPF' else .17),t,t.diagnosis,t.q<.05)
fig.legend(handles=[Line2D([],[],lw=1,marker=shape[d],color=colors[d],ms=4.5,label=l)for d,l in [('IPF','IPF (n = 5)'),('fHP','fHP (n = 10)')]],bbox_to_anchor=(42/180,1-97/H),loc='center',ncol=2,frameon=False,handlelength=1,handletextpad=.4,columnspacing=1.1)
output(23)
H=117;fig=plt.figure(figsize=(180/25.4,H/25.4))
tag(1,'A');tag(81,'B')
def heat(x,y,w,h,d,r,labels,t,code):
 ax=axes(x,y,w,h)
 d=d.assign(signal=np.sign(d.effect)*-np.log10(d.p))
 z=d.pivot_table(index='gene',columns='key',values='signal',aggfunc='median').reindex(index=r.gene,columns=[i for i,j in labels])
 tab=z.rename(columns=dict(labels)).copy();tab['q']=r.q.values;tab['pc_p']=r.p.values
 tab.to_csv('plot_'+code+'.tsv',sep='\t')
 im=ax.imshow(z.values,aspect='auto',interpolation='none',cmap=cmap,vmin=-5,vmax=5)
 for i,j in zip(*np.where(np.isnan(z))):
  ax.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor='#F1F3F5',linewidth=.25,edgecolor='white'))
  ax.plot(j,i,'x',c='k',ms=3,mew=.55)
 for v in np.arange(1,len(labels))-.5: ax.axvline(v,color='white',lw=.55)
 for v in np.arange(1,len(z))-.5: ax.axhline(v,color='white',lw=.55)
 ax.set_xticks(range(len(labels)),[j for i,j in labels],rotation=45,ha='right',rotation_mode='anchor')
 ax.set_yticks(range(len(z)),list(r.gene) if code=='24A' else list(r.gene.str.capitalize().str.replace('N-acetyl','N-Acetyl')))
 ax.tick_params(length=0,pad=2.5)
 for spine in ax.spines.values():spine.set_visible(False)
 for i,q in enumerate(r.q):ax.text(1+7.6/w,i,fmt(q),va='center',ha='center',transform=ax.get_yaxis_transform())
 label(x+w+7.6,6,'q',ha='center',style='italic')
 title(x+w/2,5,t)
 return im
p=read('protein/protein_input').query('unit=="subject" and tissue!="saliva"').copy()
p['key']=p.study+p.condition
r=read('protein/subjects').query('q<.05').sort_values(['sign','q'])
lab=[('GSE317366CD','CD'),('GSE317366UC','UC'),('GSE197546Active sJIA','sJIA'),('ImmunAIDStill','Still'),('ImmunAIDBehcet','Behçet')]
im=heat(20,10,45,50,p,r,lab,'Circulating proteins','24A')
m=read('protein/metabolite_input').rename(columns={'matched_label':'gene'})
m['key']=m.condition
r=read('protein/metabolites').query('q<.05').rename(columns={'matched_label':'gene'}).sort_values(['sign','q'])
heat(121,10,45,87.5,m,r,[(i,i)for i in ['CD','UC','GBS','Prostatitis','COPD','RA']],'Circulating metabolites','24B')
cb=fig.colorbar(im,cax=axes(20,86,45,3),orientation='horizontal',ticks=[-5,0,5],extend='both')
cb.ax.tick_params(length=2,pad=1)
label(42.5,82,'Signed −log10 P',ha='center',fontsize=10)
label(42.5,103,'×   No estimate',ha='center')
output(24)
