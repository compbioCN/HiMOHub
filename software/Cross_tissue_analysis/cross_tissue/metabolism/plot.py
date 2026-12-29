import os
from pathlib import Path
import pandas as pd,numpy as np,matplotlib as mpl,fitz
from matplotlib import pyplot as plt,font_manager as fm,colors
D=Path(__file__).resolve().parent
for fn in ['ARIAL.TTF','ARIALBD.TTF']:fm.fontManager.addfont(os.environ['ARIAL_DIR']+'/'+fn)
for w in ['normal','bold']:assert 'arial' in fm.findfont(fm.FontProperties(family='Arial',weight=w),fallback_to_default=False).lower()
mpl.rcParams.update({'font.family':'Arial','font.size':9,'axes.labelsize':10,'axes.titlesize':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65})
g,d,c,r=[pd.read_table(D/(k+'.tsv'))for k in ['tissue_associations','direct_contrasts','circulation','replication']]
W,H=180,187
fig=plt.figure(figsize=(W/25.4,H/25.4))
def ax(x,y,w,h):return fig.add_axes([x/W,(H-y-h)/H,w/W,h/H])
def label(x,y,s,fs=9,ha='center',w='normal'):
 fig.text(x/W,1-y/H,s,size=fs,weight=w,ha=ha,va='center')
for i,x,y,t,xc in [('A',1,5,'Intestinal RNA (156 participants)',49),('B',94,5,'IFN minus S100',139),('C',1,113,'Serum and plasma metabolites',95)]:
 label(x,y,i,14,'left','bold');label(xc,y,t,10,'center','bold')
def fmt(q):return '<0.001'if q<.001 else '%.3f'%q
blue,red,teal='#276D9F','#E05F48','#60A897'
for side in [0,1]:
 a=ax(18 if not side else 111,17,42 if not side else 49,74)
 a.set_yticks(np.arange(len(d)),d.gene);a.set_ylim(len(d)-.5,-.5)
 a.set_xlim((-.51,.75) if not side else (-.9,.9));a.axvline(0,lw=.7,c='black',ls=':')
 a.set_xticks([-.4,0,.4]if not side else [-.8,-.4,0,.4,.8])
 a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
 a.set_xlabel('Standardized coefficient' if not side else 'Difference in coefficients')
 for j in range(1,len(d)):
  if d.group[j]!=d.group[j-1]:a.axhline(j-.5,lw=.65,color='#cedbe7',zorder=-1)
 for i,v in d.iterrows():
  items=[v]if side else [g[(g.gene==v.gene)&(g.predictor==k)].iloc[0]for k in ['IFN','S100']]
  for m,l in enumerate(items):
   x=l.IFN_minus_S100 if side else l.beta;y=i if side else i+.19*(m*2-1)
   col=teal if side else [blue,red][m]
   a.errorbar(x,y,xerr=np.array([[x-l.lo],[l.hi-x]]),fmt='o' if not m else 's',ms=4,ecolor=col,lw=1,mec=col,mfc=col if l.q<.05 else 'white',mew=.85)
   a.text(1.17 if side else [1.16,1.55][m],i,fmt(l.q),va='center',ha='center',transform=a.get_yaxis_transform())
 if side:a.text(1.17,-1.4,'q',va='center',ha='center',transform=a.get_yaxis_transform())
 else:
  for x,t in [(1.16,'IFN q'),(1.55,'S100 q')]:a.text(x,-1.4,t,va='center',ha='center',transform=a.get_yaxis_transform())
 if not side:
  for j,(col,t)in enumerate([(blue,'IFN'),(red,'S100')]):
   a.plot(.23+j*.38,-1.43,marker='os'[j],c=col,markersize=4,transform=a.get_yaxis_transform(),clip_on=False)
   a.text(.28+j*.38,-1.43,t,transform=a.get_yaxis_transform(),va='center')
groups=['Branched-chain amino acids','Aromatic amino acids','Purine catabolites','Sulfur amino acids','Arginine cycle','Tryptophan and kynurenine']
disease=['CD','UC','RA','GBS','COPD','Prostatitis']
a=ax(53,129,95,40)
colorscale=colors.LinearSegmentedColormap.from_list('effects',[blue,'white',red])
Y=c.pivot(index='group',columns='disease',values='effect').loc[groups,disease]
im=a.imshow(Y.values,aspect='auto',vmin=-1.1,vmax=1.1,cmap=colorscale)
a.set_yticks(range(6),groups);a.set_xticks(range(6),disease);a.tick_params(top=True,bottom=False,labeltop=True,labelbottom=False,length=0,pad=4)
for sp in a.spines.values():sp.set_visible(False)
for i in range(6):
 for j in range(6):
  if pd.isna(Y.iloc[i,j]):a.text(j,i,'×',va='center',ha='center')
 a.text(1.153,i,fmt(r.set_index('group').loc[groups[i],'q']),va='center',ha='center',weight='bold' if r.set_index('group').loc[groups[i],'q']<.05 else 'normal',transform=a.get_yaxis_transform())
 if i<5:a.axhline(i+.5,c='white',lw=1);a.axvline(i+.5,c='white',lw=1)
label(162.5,123,'Replication q')
cb=fig.colorbar(im,cax=ax(53,173,63,3),orientation='horizontal',ticks=[-1,-.5,0,.5,1]);cb.ax.tick_params(length=2,pad=1)
label(29,175,'Case–control effect');label(147,175,'×  No estimate')
fig.savefig(D/'Metabolism.pdf');fig.savefig(D/'Preview.png',dpi=120)
doc=fitz.open(D/'Metabolism.pdf');p=doc[0]
assert all('Arial' in f[3]for f in p.get_fonts())
assert all(p.rect.contains(fitz.Rect(w[:4]))for w in p.get_text('words'))
for k,x,y,x1,y1 in [('A',0,0,93,107),('B',93,0,180,107),('C',0,107,180,H)]:
 out=fitz.open();clip=fitz.Rect(x,y,x1,y1)*(72/25.4)
 pg=out.new_page(width=clip.width,height=clip.height);pg.show_pdf_page(pg.rect,doc,0,clip=clip)
 out.save(D/('Metabolism_'+k+'.pdf'))
