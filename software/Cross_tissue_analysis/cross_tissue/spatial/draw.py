"""Standalone vector figure replay from the spatial TSVs."""
from pathlib import Path
import os, numpy as np, pandas as pd
import matplotlib as mpl
from matplotlib import pyplot as plt,font_manager,colors
from matplotlib.lines import Line2D
import fitz
D=Path(__file__).resolve().parent
fonts=Path(os.getenv('ARIAL_DIR','fonts'))
for f in ['ARIAL.TTF','ARIALBD.TTF']:
    font_manager.fontManager.addfont(str(fonts/f))
for w in ['normal','bold']:
    path=font_manager.findfont(font_manager.FontProperties(family='Arial',weight=w),fallback_to_default=False)
    assert 'arial' in Path(path).name.lower()
mpl.rcParams.update({'font.family':'Arial','font.size':9,'axes.labelsize':10,'axes.titlesize':10,'legend.fontsize':9,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','axes.unicode_minus':True})
def read(s):return pd.read_table(D/(s+'.tsv'))
sites,overall,skin,rm,im,protein,rank=[read(k) for k in ['sites','across_sites','skin_pairs','RNA_map','IF_map','IF_specimens','IF_ranks']]
W,H=180,215
fig=plt.figure(figsize=(W/25.4,H/25.4))
def panel(x,t,w,h):return fig.add_axes([x/W,1-(t+h)/H,w/W,h/H])
def label(x,y,text,**kwargs):
    fig.text(x/W,1-y/H,text,va='center',**kwargs)
def title(x,y,text):label(x,y,text,ha='center',size=10,weight='bold')
def tag(x,y,char):label(x,y,char,weight='bold',size=14)
def fmt(v):return '<0.001' if v<.001 else f'{v:.3f}'
def marker(x,y,c,filled=True):
    fig.add_artist(Line2D([x/W],[1-y/H],lw=0,marker='o',mec='black',mew=.65,ms=5,mfc=c if filled else 'white',transform=fig.transFigure))
def setup(a,n,limits,xticks,ticks,xl):
    a.set_ylim(n-.5,-.5)
    a.set_xlim(*limits);a.set_xticks(xticks)
    a.set_yticks(range(n),ticks)
    a.tick_params(axis='y',length=0,pad=4)
    a.set_xlabel(xl,labelpad=2)
    a.spines['left'].set_visible(False)
    a.axvline(0,c='k',lw=.65,ls=(0,(3,2)),zorder=-3)
    for k in range(n-1):a.axhline(k+.5,c='#d5dbe1',lw=.5,zorder=-3)
def effect(a,z,y,col,filled):
    a.plot([z.lo,z.hi],[y,y],c='k',lw=1,zorder=2)
    a.plot(z['mean'],y,marker='o',mec='k',mfc=col if filled else 'white',ms=5,mew=.65,zorder=3)
pal=['#276D9F','#EA945A','#726BAE']
lineagepal={'Myeloid':'#8AB6D6','T cell':'#C7AED5','Fibroblast':'#60A897'}
cm=colors.LinearSegmentedColormap.from_list('Grid',['#8AB6D6','white','#E5948E'])
sitesort=['Skin','Gland','Lung','Synovium','Brain']
rows=['Myeloid','T cell','B cell','Fibroblast','Endothelial','Epithelial']
def heatmap(j,program):
    x=1+j*90
    tag(x,4,'AB'[j]);title(x+45,4,program+' RNA neighborhoods')
    a=panel(x+22,17,53,34)
    d=sites[sites.program==program].set_index(['lineage','tissue'])
    m=np.array([[d.loc[(c,t),'mean']for t in sitesort]for c in rows])
    hh=a.imshow(m,aspect='auto',cmap=cm,vmin=-.07,vmax=.07)
    a.set_yticks(range(len(rows)),rows)
    a.set_xticks(range(5),['Skin','Gland','Lung','Synovium','Brain'],rotation=30,ha='left',rotation_mode='anchor')
    a.xaxis.tick_top();a.tick_params(length=0,pad=2)
    for spine in a.spines.values():spine.set_visible(False)
    for k in range(4):a.axvline(k+.5,c='white',lw=1)
    for k in range(5):a.axhline(k+.5,c='white',lw=1)
    a.text(1.126,1.06,'Site q',weight='bold',ha='center',transform=a.transAxes)
    for i,c in enumerate(rows):
        for l,t in enumerate(sitesort):
            q=d.loc[(c,t),'q']
            if q<.05:a.text(l,i,'**' if q<.01 else '*',weight='bold',size=12,ha='center',va='center')
        q=overall.set_index(['program','cell']).loc[(program,c),'q']
        a.text(1.126,i,fmt(q),ha='center',va='center',transform=a.get_yaxis_transform(),weight='bold' if q<.05 else 'normal')
    return hh
h=heatmap(0,'IFN');heatmap(1,'S100')
fig.colorbar(h,cax=panel(66,54,40,2.4),ticks=[-.07,0,.07],orientation='horizontal')
label(61,55,'Near − far correlation',ha='right')
label(114,55,'Within sites   * q < 0.05   ** q < 0.01')
# Spatial spots and protein measurements. Panels use independent measured coordinates.
cm2=colors.LinearSegmentedColormap.from_list('Field',['#276D9F','#dae4ec','#E05F48'])
def mapset(frame,top,names,titles,letter,main,kind):
    tag(1,top,letter);title(43,top,main)
    n=len(names);axiswidth=77/n
    for k,col in enumerate(names):
        label(3+(k+.5)*axiswidth,top+6,titles[k],ha='center')
        a=panel(3+k*axiswidth,top+9,axiswidth-1,29)
        x,y=frame.x,frame.y;z=frame[col]
        z=(z-z.mean())/z.std(ddof=0)
        assert z.notna().sum()>900
        order=np.argsort(np.abs(z.to_numpy()))
        h=a.scatter(x.iloc[order],y.iloc[order],c=z.iloc[order],cmap=cm2,vmin=-2,vmax=2,s=2.6 if kind=='RNA' else 4.7,lw=0)
        a.invert_yaxis();a.set_aspect('equal');a.margins(.025);a.axis('off')
    cb=fig.colorbar(h,cax=panel(81,top+10,2.2,25),ticks=[-2,0,2]);cb.ax.tick_params(pad=1,length=2)
    label(82,top+7,'z',ha='center',weight='bold')
mapset(rm,66,['myeloid_neighbors','IFN','S100'],['Myeloid','IFN','S100'],'C','Psoriatic skin · spatial RNA','RNA')
tag(93,66,'D');title(140,66,'Paired skin biopsies')
for x,c,txt in [(114,True,'Lesional'),(139,False,'Nonlesional')]:
    marker(x,72,'black',c);label(x+3,72,txt)
a=panel(120,77,45,25)
setup(a,3,(-.025,.055),[-.02,0,.02,.04],['Myeloid · IFN','Myeloid · S100','T cell · IFN'],'Near − far correlation')
from scipy.stats import t
units=read('units')
a.text(1.14,1.065,'Pair q',weight='bold',ha='center',transform=a.transAxes)
for j,(c,p) in enumerate([('Myeloid','IFN'),('Myeloid','S100'),('T cell','IFN')]):
    sub=units[(units.lineage==c)&(units.program==p)&(units.tissue=='Skin')].pivot(index=['study','unit'],columns='group',values='gap').dropna(subset=['lesion','reference'])
    assert len(sub)==21
    for l,kind in enumerate(['lesion','reference']):
        y=sub[kind];m=y.mean();hw=t.ppf(.975,len(y)-1)*y.std(ddof=1)/np.sqrt(len(y))
        effect(a,pd.Series({'mean':m,'lo':m-hw,'hi':m+hw}),j+(-.15 if not l else .15),lineagepal[c],l==0)
        assert m-hw>=a.get_xlim()[0] and m+hw<=a.get_xlim()[1]
    a.text(1.14,j,fmt(skin.set_index(['lineage','program']).loc[(c,p),'q']),ha='center',va='center',transform=a.get_yaxis_transform())
mapset(im,116,['CD45','CD68','PanCK'],['CD45','CD68','PanCK'],'E','Psoriatic skin · immunofluorescence','IF')
tag(93,116,'F');title(140,116,'CD45 neighborhood contrast')
projects=['GSE234713','GSE283625','GSE314158']
classes=['CD3','CD3','CD68']
names=['Colon I','Colon II','Skin']
a=panel(119,122,45,32)
setup(a,6,(-.04,1.06),[0,.25,.50,.75,1.0],[f'{n} · {m}' for n,target in zip(names,classes) for m in (target,'PanCK')],'Near − far difference (log2)')
a.text(1.15,1.05,'q',weight='bold',ha='center',transform=a.transAxes)
for j,(g,m) in enumerate(zip(projects,classes)):
    for l,markername in enumerate([m,'PanCK']):
        z=rank[(rank.project==g)&(rank.target==markername)&(rank.distance=='delta')].iloc[0]
        effect(a,z,2*j+l,pal[j],l==0)
        a.text(1.15,2*j+l,fmt(z.q),ha='center',va='center',transform=a.get_yaxis_transform())
for j,(g,m) in enumerate(zip(projects,classes)):
    x=1+60*j
    tag(x,168,'GHI'[j]);title(x+31,168,f'{names[j]} · {m}')
    a=panel(x+14,174,43,30)
    f=protein[(protein.project==g)&(protein.target==m)].groupby('record')[['near','far']].mean().to_numpy()
    for v in f:
        a.plot([0,1],v,color=pal[j],marker='o',ms=3.8,mec='black',mew=.45,lw=.85)
    a.set_xlim(-.22,1.22);a.set_xticks([0,1],['1–6','19–24'])
    a.set_xlabel('Neighbor rank',labelpad=1);a.set_ylabel('Δ log2 intensity',labelpad=2)
    a.set_ylim([-.06,1.47] if j<2 else [-.015,.335])
    a.set_yticks([0,.5,1] if j<2 else [0,.1,.2,.3])
    assert min(f.ravel())>a.get_ylim()[0] and max(f.ravel())<a.get_ylim()[1]
    a.text(.60,.95,f'n = {len(f)}',ha='center',va='top',transform=a.transAxes)
fig.savefig(D/'Spatial.pdf')
fig.savefig(D/'Preview.png',dpi=170)
doc=fitz.open(D/'Spatial.pdf');page=doc[0]
fonts=page.get_fonts()
assert len(fonts)==2 and all('Arial' in f[3] and len(doc.extract_font(f[0])[3])>1000 for f in fonts)
spans=[z for b in page.get_text('dict')['blocks'] for l in b.get('lines',[]) for z in l['spans']]
assert min(z['size'] for z in spans)>=8.99 and all(z['color']==0 for z in spans)
assert max(z['size'] for z in spans)<=14.01
print('Fonts',[(r[3],r[2]) for r in fonts],sorted(set(round(z['size'],1) for z in spans)))
print('Outside',[(z['text'],z['bbox'])for z in spans if not fitz.Rect(z['bbox']) in page.rect])
assert all(fitz.Rect(z['bbox']) in page.rect for z in spans)
# Crop vector panels at native scale. Both heatmaps include the original color key.
(D/'panels').mkdir(exist_ok=True)
def rect(x0,y0,x1,y1):
    return fitz.Rect(*(i*72/25.4 for i in [x0,y0,x1,y1]))
for k,coords in zip('ABCDEFGHI',[(0,0,90,52),(90,0,180,52),(0,63,91,112),(91,63,180,112),(0,112,91,164.5),(91,112,180,164.5),(0,164.5,60,215),(60,164.5,120,215),(120,164.5,180,215)]):
    box=rect(*coords)
    one=fitz.open();ht=box.height+(15*72/25.4 if k in 'AB' else 0)
    pg=one.new_page(width=box.width,height=ht)
    pg.show_pdf_page(fitz.Rect(0,0,box.width,box.height),doc,0,clip=box)
    if k in 'AB':
        pg.show_pdf_page(rect(0,52,90,62),doc,0,clip=rect(22,52,112,62))
        pg.show_pdf_page(rect(12,62,77,67),doc,0,clip=rect(113,52.5,178,57.5))
    one.save(D/'panels'/f'{k}.pdf',garbage=4,deflate=True)
for k in 'ABCDEFGHI':
    preview=fitz.open(D/'panels'/f'{k}.pdf')
    px=preview[0].get_pixmap(matrix=fitz.Matrix(2,2))
    px.save(D/'panels'/f'{k}.png')
    assert k in preview[0].get_text()
    if k in 'AB': assert preview[0].get_text().count('0.07')==2
