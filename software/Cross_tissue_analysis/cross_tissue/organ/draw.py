"""Render at 180 mm with embedded Arial. No dependence on the private build."""
from pathlib import Path
import os
import numpy as np,pandas as pd
import matplotlib as mpl
from matplotlib import pyplot as plt,font_manager,colors
import fitz
D=Path(__file__).resolve().parent
fonts=Path(os.getenv('ARIAL_DIR','fonts'))
for f in ['ARIAL.TTF','ARIALBD.TTF']:
    font_manager.fontManager.addfont(str(fonts/f))
for w in ['normal','bold']:
    path=font_manager.findfont(font_manager.FontProperties(family='Arial',weight=w),fallback_to_default=False)
    assert 'arial' in Path(path).name.lower()
mpl.rcParams.update({'font.family':'Arial','font.size':9,'axes.labelsize':10,'axes.titlesize':10,'legend.fontsize':9,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','axes.unicode_minus':True})
pairs,summary,common,tests=[pd.read_table(D/(name+'.tsv')) for name in ['transfer_pairs','transfer','support','support_programs']]
W,H=180,181
fig=plt.figure(figsize=(W/25.4,H/25.4))
def panel(x,t,w,h):return fig.add_axes([x/W,1-(t+h)/H,w/W,h/H])
def label(x,y,text,**kwargs):
    fig.text(x/W,1-y/H,text,va='center',**kwargs)
def tag(x,y,char):label(x,y,char,weight='bold',size=14)
def title(x,y,text):label(x,y,text,ha='center',size=10,weight='bold')
tags=['Epithelial','MonoMac','T']
cells=['Epithelial','Mono/mac','T cells']
palette=['#E05F48','#8AB6D6','#C7AED5']
ink=['#276D9F','#EA945A']
cm=colors.LinearSegmentedColormap.from_list('Overlap',['white','#8AB6D6'])
organs=['Gut','Lung','Skin']
for j,q in enumerate(tags):
    start=1+j*54
    tag(start,4,'ABC'[j])
    title(start+29,4,['Epithelial cells','Monocytes/macrophages','T cells'][j])
    ax=panel(start+10,9,36,36)
    mat=np.zeros((3,3))
    for _,row in pairs[(pairs['mode']=='main')&(pairs.lineage==q)].iterrows():
        a,b=map(organs.index,row.organ_pair.split(' / '))
        mat[a,b]=mat[b,a]=100*row.overlap
    im=ax.imshow(mat,vmin=0,vmax=65,cmap=cm)
    ax.set_xticks(range(3),organs)
    ax.set_yticks(range(3),organs)
    ax.tick_params(length=0,pad=3)
    for spine in ax.spines.values():spine.set_visible(False)
    for v in (.5,1.5):ax.axhline(v,c='white',lw=1);ax.axvline(v,c='white',lw=1)
cb=fig.colorbar(im,cax=panel(161,9,3.1,36),ticks=[0,20,40,60]);cb.set_label('Overlap (%)',labelpad=3)
def marker(x,y,c,m='o',filled=True):
    fig.add_artist(plt.Line2D([x/W],[1-y/H],lw=0,marker=m,mec='black',mew=.65,ms=5.5,mfc=c if filled else 'white',transform=fig.transFigure))
def setup(ax,lim,tick,yl,xt):
    ax.set_xlim(*lim);ax.set_xticks(tick);ax.set_ylim(len(yl)-.5,-.5)
    ax.set_yticks(range(len(yl)),yl);ax.tick_params(axis='y',length=0,pad=4)
    ax.set_xlabel(xt,labelpad=2)
    ax.spines['left'].set_visible(False)
    if lim[0]<0:ax.axvline(0,color='k',lw=.65,ls=(0,(3,2)),zorder=-3)
    for k in range(len(yl)-1):ax.axhline(k+.5,c='#d5dbe1',lw=.5,zorder=-3)
def point(ax,row,k,col,marker='o',filled=True,key='value',sign=1):
    x=row[key]*sign
    ax.plot([row.lo*sign,row.hi*sign],[k,k],c='k',lw=1.0,zorder=2)
    ax.plot(x,k,marker=marker,mec='k',mfc=col if filled else 'white',ms=5.5,mew=.65,zorder=3)
tag(1,56,'D')
title(50,56,'Tissue contrasts in 33 test sources')
a=panel(24,67,67,42)
setup(a,(-.04,.32),[0,.1,.2,.3],cells,'Within- minus across-tissue ρ')
for i,(var,marker_,position,txt) in enumerate(zip(['observed','mixture','remaining'],['o','s','D'],[15,39,61],['Observed','Mixture','Residual'])):
    marker(position,62,'black',marker_,i!=1);label(position+3,62,txt)
    for j,q in enumerate(tags):
        z=summary[(summary['mode']=='main')&(summary.lineage==q)].set_index('statistic')
        point(a,z.loc[var],j+(i-1)*.25,palette[j],marker_,i!=1)
        if i==2:
            value=z.loc[var].q60
            a.text(z.loc[var].hi+.013,j+.25,'q = %.3f'%value,va='center')
tag(95,56,'E')
title(140,56,'Matched cluster weights')
a=panel(118,67,59,42)
setup(a,(0,.205),[0,.05,.10,.15,.20],['Mono/mac','T cells'],'Within- minus across-tissue ρ')
for j,q in enumerate(tags[1:]):
    for l,w in enumerate(['Matched','Additional']):
        xx=common[(common.panel==w)&(common.min_mass==.1)&(common.lineage==q)].set_index('measure')
        for i,v in enumerate(['observed','common']):
            point(a,xx.loc[v],j+(-.34+.2*i+.47*l),ink[l],['s','o'][i],bool(i),key='delta')
for pos,m,txt in [(113,'s','Observed'),(138,'o','Standardized')]:
    marker(pos,62,'black',m,m=='o');label(pos+3,62,txt)
for pos,l,txt in [(43,0,'26 donor-based sources'),(97,1,'33 pooled sources')]:
    marker(pos,125,ink[l]);label(pos+3,125,txt)
for j,(lineage,pr,contrasts,xmin,xmax,ticks,caption) in enumerate([
    ('MonoMac','S100 response',[('Lung','Gut'),('Lung','Skin'),('Gut','Skin')],-.1,.28,[-.1,0,.1,.2],'S100 in monocytes/macrophages'),
    ('T','ADAM12 / IL23R',[('Gut','Lung'),('Gut','Skin'),('Lung','Skin')],-.025,.055,[-.02,0,.02,.04],'ADAM12 / IL23R in T cells')]):
    x=1+j*91
    tag(x,132,'FG'[j]);title(x+47,132,caption)
    a=panel(x+21,137,53,32)
    setup(a,(xmin,xmax),ticks,[l+' − '+r for l,r in contrasts],'Difference at matched weights')
    a.text(1.12,1.045,'q',ha='center',transform=a.transAxes,weight='bold')
    for i,(left,right) in enumerate(contrasts):
        for l,w in enumerate(['Matched','Additional']):
            zz=tests[(tests.program==pr)&(tests.lineage==lineage)&(tests.panel==w)&tests.left.isin([left,right])&tests.right.isin([left,right])]
            assert len(zz)==1
            row=zz.iloc[0]
            y=i+(.151 if l else -.151)
            point(a,row,y,ink[l],key='common',sign=1 if left==row.left else -1)
            v=('<0.001' if row.q<.001 else f'{row.q:.3f}')
            a.text(1.12,y,v,ha='center',va='center',transform=a.get_yaxis_transform())
fig.savefig(D/'Organ_reconstruction.pdf')
fig.savefig(D/'Preview.png',dpi=170)
doc=fitz.open(D/'Organ_reconstruction.pdf');page=doc[0]
used=page.get_fonts();assert len(used)==2
assert all('Arial' in f[3] and len(doc.extract_font(f[0])[3])>1000 for f in used)
spans=[z for b in page.get_text('dict')['blocks'] for l in b.get('lines',[]) for z in l['spans']]
assert min(z['size'] for z in spans)>=8.99 and all(z['color']==0 for z in spans)
assert max(z['size'] for z in spans)<=14.01
assert all(fitz.Rect(z['bbox']) in page.rect for z in spans)
print('Embedded',[(r[3],r[2]) for r in used],len(spans),'spans; sizes',sorted(set(round(z['size'],1) for z in spans)))
