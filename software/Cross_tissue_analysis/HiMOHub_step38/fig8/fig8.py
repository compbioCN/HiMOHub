"""Reproduce Figure 8 from the public aggregate tables. No participant records."""
from pathlib import Path
import os,sys
import numpy as np
import pandas as pd
import fitz
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.patches import Patch,Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
from matplotlib.transforms import Bbox
from scipy.stats import spearmanr, false_discovery_control

out=Path(__file__).resolve().parent
src=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else out.parents[1]/"HiMOHub_step37"
fonts=Path(os.environ.get("ARIAL_DIR","fonts"))
for f in ["ARIAL.TTF","ARIALBD.TTF"]:
    if (fonts/f).exists(): fm.fontManager.addfont(fonts/f)
for w in ["normal","bold"]:
    f=fm.findfont(fm.FontProperties(family='Arial',weight=w),fallback_to_default=False)
    assert fm.get_font(f).family_name=="Arial",f
mpl.rcParams.update({"font.family":"Arial","font.size":9,"axes.labelsize":10,
    "axes.titlesize":10,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False,
    "axes.linewidth":.65,"xtick.major.width":.65,"ytick.major.width":.65,
    "xtick.major.size":2.5,"ytick.major.size":2.5,"axes.labelpad":3,"savefig.dpi":600})
def table(tag):
    return pd.read_table(src/(tag+".tsv"))
W,H=180.,222.
fig=plt.figure(figsize=(W/25.4,H/25.4))
def axes(x,y,w,h):return fig.add_axes([x/W,(H-y-h)/H,w/W,h/H])
def text(x,y,s,align="center",size=9,**kw):
    return fig.text(x/W,(H-y)/H,s,ha=align,va="center",size=size,**kw)
red,blue,teal,purple,light="#E05F48","#276D9F","#60A897","#726BAE","#8AB6D6"
def caption(i,x,y,lab):
    text(x,y,i,"left",14,weight="bold")
    text(x+7,y,lab,"left",10,weight="bold")
def lbl(ax,x,y,lab,dx,dy):
    ax.annotate(lab,(x,y),xytext=(dx,dy),textcoords="offset points",
         ha="left" if dx>0 else "right",va="center",
         arrowprops=dict(arrowstyle="-",lw=.55,shrinkA=1.5,shrinkB=3,color="black"))
def baseline(a):
    for f in [a.axhline,a.axvline]: f(0,color='#b3c4d1',lw=.6,zorder=0)
def qval(n):
    if pd.isna(n):return "–"
    return "<0.001" if n<.001 else f"{n:.3f}"
def legend(a,handles,ncol,xy):
    a.legend(handles=handles,loc='center',bbox_to_anchor=xy,frameon=False,
       handletextpad=.4,handlelength=1.,columnspacing=.9,ncol=ncol)
def forest(a,n):
    a.set(yticks=np.arange(len(n)),yticklabels=n,ylim=(len(n)-.5,-.5))
    a.tick_params(axis='y',length=0,pad=4)
    a.axvline(0,color="black",lw=.6,ls=':')
    a.spines['left'].set_visible(False)
def point(a,x,y,low,high,c,s):
    a.errorbar(x,y,xerr=[[x-low],[high-x]],fmt=s,ms=4.7,color=c,lw=1.2,mew=.85,capsize=2)
def qcol(a,i,xx,yy,head=False):
    a.text(xx,i,yy,transform=a.get_yaxis_transform(),ha="center",va="center",
           fontstyle="italic" if head else "normal")

caption('A',1,4,'Skin and gut proteomes')
caption('B',92,4,'Direction of RNA change')
caption('C',1,79,'Intestinal injury in IBDome (n = 50)')
caption('D',92,79,'Intestinal injury in MSCCR (n = 451)')
caption('E',1,151,'Serum and intestinal RNA (n = 156)')
caption('F',92,151,'Transcript versus program')

m=table("skinprotein/shared_tissue").set_index("gene")
assert m.index.is_unique and len(m)==498 and m.both.sum()==15
assert m.sign_q.notna().sum()==250
test=m.sign_p.notna()
np.testing.assert_allclose(false_discovery_control(m.loc[test,'sign_p']),m.loc[test,"sign_q"],rtol=1e-7)
a=axes(15,11,72,49)
a.set(xlim=(-3.45,5.4),ylim=(-1.65,3.4),xlabel='Psoriatic skin protein log2 ratio',
    ylabel='UC mucosal protein log2 ratio',xticks=range(-3,6),yticks=range(-1,4))
baseline(a)
for hit in [False,True]:
    d=m[m.both==hit]
    a.scatter(np.log2(d.skin_fc),np.log2(d.gut_fc),s=23 if hit else 8,
      c=np.where(d.skin_fc>1,red,blue) if hit else light,lw=.4 if hit else 0,
      edgecolors='black',alpha=1 if hit else .66)
a.text(.024,.95,"498 proteins",transform=a.transAxes,va="top")
for name,u,v in [('S100A8',-4,11),('S100A9',-19,4),('IFI16',9,-9),('OGN',19,2)]:
    r=m.loc[name]
    lbl(a,np.log2(r.skin_fc),np.log2(r.gut_fc),name,u,v)

a=axes(113,13,51,50.5)
z=table('skinprotein/panel_b').set_index('gene')
keyfull=table('skinprotein/panel_b_key')
key=keyfull.drop_duplicates("block_id")
assert z.columns.tolist()==key.block_id.tolist()
# The source archive is sorted by ingestion date. Group by tissue and sort source numbers numerically.
order=['Skin '+str(i+1) for i in range(10)]+['Gut '+str(i+1) for i in range(6)]
key=key.set_index("column").loc[order].reset_index()
z=z.loc[:,key.block_id]
assert key.column.str.split().str[0].tolist()==['Skin']*10+['Gut']*6
assert z.index.tolist()==m[m.both].index.tolist()
t=m.loc[z.index]
assert not (z==0).any().any()
assert np.all((t.positive_RNA.isna()) | (t.positive_RNA.eq((z>0).sum(axis=1))))
for organ in ['Skin','Gut']:
    subset=z.loc[:,key.loc[key.column.str.startswith(organ),'block_id']]
    assert np.array_equal(t[organ+'_positive'].fillna(0).to_numpy(),subset.gt(0).sum(axis=1).to_numpy())
    assert np.array_equal(t[organ+'_blocks'].fillna(0).to_numpy(),subset.notna().sum(axis=1).to_numpy())
z.set_axis(order,axis=1).to_csv(out/'panel_b.tsv',sep='\t')
keyfull.set_index('column').loc[order].to_csv(out/'panel_b_key.tsv',sep='\t')
assert t.loc[t.all_RNA].index.tolist()==['S100A8','IFI16','S100A9']
a.imshow(np.sign(z.to_numpy()),interpolation='none',aspect='auto',vmin=-1,vmax=1,
         cmap=ListedColormap([blue,'white',red]))
a.set(yticks=range(len(z)),yticklabels=z.index,xticks=[])
for spine in a.spines.values():spine.set_visible(False)
a.tick_params(length=0,pad=3)
for i in range(len(z)):
    v=t.iloc[i].sign_q
    qcol(a,i,1.16,f'{v:.5f}' if v<.01 else qval(v))
for j in np.arange(.5,len(z),1):a.axhline(j,color='white',lw=.43)
for j in np.arange(.5,16,1):a.axvline(j,color='white',lw=1.8 if j==9.5 else .43)
for x,s in [(4.5,'Skin (10)'),(12.5,'Gut (6)')]:a.text(x,-1.29,s,ha='center',va='center')
qcol(a,-1.29,1.16,'q',True)
legend(a,[Patch(facecolor=c,edgecolor="black",lw=.45,label=s)
      for c,s in [(red,'Higher'),(blue,'Lower'),('white','Missing')]],3,(.47,-.125))

t=table('gutprotein/rna_protein').query("program=='S100'").dropna(subset=['log2'])
tests=table('gutprotein/concordance')
assert len(t)==12 and len(tests)==4
np.testing.assert_allclose(false_discovery_control(tests.p),tests.q,rtol=1e-7)
for j,k in enumerate(['IBDome','MSCCR']):
    a=axes(15+j*91,86,72,47)
    baseline(a)
    r=tests.query("program=='S100' and study==@k").iloc[0]
    assert np.isclose(spearmanr(t[k+'_estimate'],t.log2).statistic,r.rho)
    a.scatter(t[k+'_estimate'],t.log2,s=23,c=[red if s.startswith("S100") else teal
       for s in t.gene],edgecolors="black",lw=.45)
    a.set(xlabel='RNA association with injury',xlim=(-1.6,3.55),ylabel='UC mucosal protein log2 ratio',
          ylim=(-.9,3.48),xticks=[-1,0,1,2,3],yticks=[0,1,2,3])
    a.text(.035,.95,'ρ = %.3f\nq = %.3g'%(r.rho,r.q),va='top',transform=a.transAxes)
    for g,u,v in [('S100A8',-8,10),('S100A9',8,0),('S100A12',-9,-2),('STEAP4',8,4),('LYZ',-10,4),('LGALS2',1,27)]:
        row=t[t.gene==g].iloc[0]
        lbl(a,row[k+'_estimate'],row.log2,g,u,v)

q=table("protein/paired")
assert len(q)==138
np.testing.assert_allclose(false_discovery_control(q.p),q.q_all,rtol=1e-7)
q=q.query("injury_adjusted and dx=='Both'")
n=['CXCL9','CXCL10','CXCL11','S100A12','CXCL8']
a=axes(21,164,50,45.5)
forest(a,n)
legs=[]
for j,(c,mark,lab) in enumerate([(blue,'o','Cognate RNA'),(red,'s','Program')]):
    sel=q[q.test.eq('Same target')==(j==0)].set_index('feature')
    legs.append(Line2D([],[],color=c,lw=1,ms=4.8,marker=mark,label=lab))
    for i,k in enumerate(n):
        r=sel.loc[k]
        assert r.n==156
        y=i-.17+.34*j
        point(a,r.beta,y,r.lo,r.hi,c,mark)
        qcol(a,y,1.18,qval(r.q_all))
a.set(xlim=(-.14,.64),xticks=[0,.2,.4,.6],xlabel='Serum association (β)')
a.axhline(2.5,color='#9aaebe',lw=.6)
legend(a,legs,2,(.44,1.119))
qcol(a,-1.1,1.18,'q',True)

d=table("protein/paired_contrasts")
assert len(d)==16
np.testing.assert_allclose(false_discovery_control(d.p_boot),d.q_boot,rtol=1e-7)
d=d[d.injury_adjusted]
assert d.target.tolist()==n+['Mean, five targets','Mean, IFN targets','Mean, S100 targets']
for i,k in enumerate(n):
    b=q.loc[q.feature.eq(k)].set_index('test').beta
    assert np.isclose(2*b['Same target']-b.sum(),d.iloc[i].difference)
a=axes(113,164,50.5,45.5)
forest(a,n+['All five','IFN','S100'])
a.axhline(4.5,color='#9aaebe',lw=.6)
a.set(xlim=(-.11,.43),xticks=[0,.1,.2,.3,.4],xlabel='Difference in β')
for i,r in enumerate(d.itertuples()):
    point(a,r.difference,i,r.lo,r.hi,blue if i<5 else purple,'o' if i<5 else 'D')
    qcol(a,i,1.18,qval(r.q_boot))
qcol(a,-1.46,1.18,'q',True)
a.text(.5,1.119,'Cognate RNA − program',ha='center',va='center',transform=a.transAxes)
fig.savefig(out/'Fig8.pdf',metadata={"Title":"Tissue proteins, intestinal injury and paired serum measurements"})
fig.savefig(out/'Preview.png',dpi=165)
# Preserve final font sizes and all vector marks in the individual PDF exports.
for i,name in enumerate("ABCDEF"):
    x=[0,91,180];y=[0,74,146,H]
    parts=(x[i%2],H-y[i//2+1],x[i%2+1],H-y[i//2])
    fig.savefig(out/('Fig8'+name+'.pdf'),bbox_inches=Bbox.from_extents(*(v/25.4 for v in parts)))
for tag in ["","A","B","C","D","E","F"]:
    with fitz.open(out/('Fig8'+tag+'.pdf')) as doc:
        p=doc[0]
        assert all('Arial' in f[3] and doc.extract_font(f[0])[-1] for f in p.get_fonts())
        spans=[s for b in p.get_text("dict",flags=0)["blocks"] for l in b["lines"]
               for s in l["spans"] if s["text"].strip()]
        assert all(8.99<=s["size"]<=14.01 and s["color"]==0 for s in spans)
        assert all((p.rect+(-1,-1,1,1)).contains(fitz.Rect(s["bbox"])) for s in spans)
        letters=[s['text'].strip()for s in spans if s['size']>13.9]
        assert sorted(letters)==list(tag or 'ABCDEF'),letters
        print('Fig8'+tag,round(p.rect.width*25.4/72,1),round(p.rect.height*25.4/72,1),'mm',len(spans),'text spans')
