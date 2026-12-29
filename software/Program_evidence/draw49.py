"""Rebuild three vector figures from the submission Source Data workbooks."""
from pathlib import Path
import os, sys
import numpy as np
import pandas as pd
from openpyxl import load_workbook
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap as CM
from functools import lru_cache
from matplotlib.backends.backend_pdf import PdfPages
root=Path(__file__).resolve().parent
src=Path(os.getenv('HIMO_DATA',root/'Source_Data'))
out=Path(os.getenv('HIMO_OUT',root/'Figures'))
out.mkdir(exist_ok=True,parents=True)
fonts=Path(os.getenv('ARIAL_DIR','.'))
for name in ['ARIAL.TTF','ARIALBD.TTF']:fm.fontManager.addfont(str(fonts/name))
for weight in [400,700]:assert 'arial' in Path(fm.findfont(fm.FontProperties(family='Arial',weight=weight),fallback_to_default=False)).name.lower()
mpl.rcParams.update({'font.family':'Arial','font.size':9,'axes.labelsize':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.labelpad':2.1,'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.pad':1.8,'ytick.major.pad':1.8,'xtick.major.width':.65,'ytick.major.width':.65,'legend.fontsize':9})
violet,teal,blue,red='#726BAE','#60A897','#276D9F','#E05F48'
study=['GSE314158','GSE283625','GSE234713']
org=[red,'#398678',blue]
cm=CM.from_list('contrast',['#235384','#77b4d1','#fcf8f4','#ef9c76','#b63431'])
@lru_cache(None)
def book(key):return load_workbook(src/(key+'.xlsx'),read_only=True,data_only=True)
def data(key,name):
 b=book(key)
 it=iter(b[name].values)
 return pd.DataFrame(it,columns=next(it))
def start(height):
 global fig,H,W
 W,H=183,height
 fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=160)
def ax(x,y,w,h):return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def text(x,y,s,size=9,b=False,ha='left',**kw):
 return fig.text(x/W,1-y/H,s,ha=ha,va='center',size=size,weight='bold' if b else 'normal',**kw)
def tag(x,y,s,label=''):
 text(x,y,s,14,True)
 if label:text(x+6.2,y+.1,label,10,True)
def line(x,y,x1,y1,c='black',lw=.55):
 fig.add_artist(plt.Line2D([x/W,x1/W],[1-y/H,1-y1/H],color=c,lw=lw,transform=fig.transFigure))
def dot(x,y,c='black',r=.56):
 fig.add_artist(mpl.patches.Ellipse((x/W,1-y/H),2*r/W,2*r/H,transform=fig.transFigure,fc=c,lw=0))
def nice(q):return '<0.001' if q<.001 else f'{q:.3f}'
def sci(q):return f'{q:.2g}'.replace('e-0','e−').replace('e-','e−') if q<.01 else f'{q:.3f}'
def save(name,title):
 fig.savefig(out/(name+'.pdf'),metadata={'Title':title,'Creator':'HiMOHub'})
 fig.savefig(out/(name+'.png'),dpi=150)
 plt.close(fig)
def heat(x,y,w,h,df,mask):
 a=ax(x,y,w,h);a.axis('off')
 z=df.to_numpy(dtype=float);m,n=z.shape
 a.pcolormesh(z,cmap=cm,vmin=-1.6,vmax=1.6,edgecolors='white',lw=.48)
 a.invert_yaxis()
 yy,xx=np.where(np.isnan(z))
 a.scatter(xx+.5,yy+.5,marker='x',s=8,lw=.55,c='black')
 yy,xx=np.where(mask)
 a.scatter(xx+.5,yy+.5,s=7,lw=.25,edgecolor='white',c='black')
def draw3():
 start(247)
 read=lambda s:data('Fig3',s)
 ca=read('A cell models');cb=read('B donor contrasts')
 labels=['RA 1','RA 2','SLE','JDM','MAFLD','MS','Sepsis','CD 1','CD 2','CD 3','CD 4','COPD 1','COPD 2','CF','Rhinitis','Sjögren','Atopic','Perio','AD','PD','ASCVD']
 rows=[('PF004',k) for k in ('T','B','MonoMac','MonoMac.05')]+[(f,k)for f in ('PF011','PF016','PF014')for k in ('MonoMac','MonoMac.06')]
 assert len(ca)==122 and len(cb)==18 and set(labels)==set(ca.label)
 types={'T':'T cells','B':'B cells','MonoMac':'Mono/macrophages','MonoMac.05':'C1QA+ macrophages','MonoMac.06':'CDKN1C+ monocytes'}
 tag(1,3.3,'A','Recurrent responses')
 text(49,3.3,'Case effect (s.d.)')
 fig.colorbar(mpl.cm.ScalarMappable(mpl.colors.Normalize(-1.6,1.6),cm),cax=ax(77,1.9,28,2.6),orientation='horizontal',ticks=[-1.6,0,1.6],format='%g').ax.tick_params(pad=1,length=1)
 dot(114,3.3);text(116,3.3,'q < 0.05');text(139,3.3,'×   Not tested')
 left,w,top,h=57,108,26,37
 for head,l,r in zip(['Blood','Ileum','Airways','Other','Cortex'],[0,7,11,15,18],[7,11,15,18,21]):
  x1=left+l*w/21;x2=left+r*w/21
  text((x1+x2)/2,11.3,head,9,True,'center');line(x1+.55,13.45,x2-.55,13.45)
 for j,k in enumerate(labels):text(left+(j+.45)*w/21,top-1,k if k!='AD' else 'Alzh.',rotation=58,rotation_mode='anchor')
 def mat(k):return ca.pivot(index=['family','cluster'],columns='label',values=k).reindex(index=rows,columns=labels)
 heat(left,top,w,h,mat('effect'),mat('q')<.05)
 for i,(_,k) in enumerate(rows):
  y=top+(i+.5)*h/10
  text(left-1,y,types[k],ha='right');text(182,y,sci(mat('recurrence_q').iloc[i].max()),ha='right')
 for j,(k,m,n) in enumerate(zip(['IFN','S100','IL1R2','Complement'],[0,4,6,8],[4,6,8,10])):
  text(1,top+(m+n)*h/20,k,9,True)
  if j:line(1,top+m*h/10,182,top+m*h/10,'#adbfcd')
 text(175.3,19.5,'Global\nq',9,True,'center')
 tag(1,67,'B')
 for j,k in enumerate(['218acb_blood','0e5c75_ileum','cdabcf_blood']):
  x=21+j*54.5
  text(x+24,67,['SLE blood','Crohn’s disease, ileum','Sepsis blood'][j],10,True,'center')
  a=ax(x,70.7,49,17.7)
  a.axvline(0,c='black',ls=':',lw=.6)
  for i,pop in enumerate(['T','B','MonoMac']):
   for u,(f,col) in enumerate(zip(['PF004','PF011'],[violet,red])):
    t=cb[(cb.stratum==k)&(cb.cluster==pop)&(cb.family==f)].iloc[0]
    y=i+(u-.5)*.39
    a.hlines(y,t.lo,t.hi,color=col,lw=1.1)
    a.scatter(t.effect,y,s=14,lw=.9,ec=col,fc=col if t.q<.05 else 'white',zorder=4)
  a.set(xlim=(-1.6,2.3),ylim=(2.51,-.51),xticks=[-1,0,1,2],yticks=range(3),yticklabels=['T cells','B cells','Mono/mac'] if j==0 else ['']*3)
  a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
 for x,k,col in [(25,'IFN',violet),(45,'S100',red)]:
  line(x-5,95.8,x+1,95.8,col,1.2);dot(x-2,95.8,col,.77);text(x+2.5,95.8,k)
 text(77,95.8,'Case effect (s.d.)',10)
 dot(130,95.8);text(132,95.8,'q < 0.05')
 d=read('CDE source_weights')
 w=d[d.subset=='All'].copy()
 w['new']=w.source_id.isin(d[d.subset=='Added'].source_id)
 w=w.sort_values(['new','gap_overall'])
 est=read('CDE matched_effects')
 b=est[est.subset=='All'].set_index('endpoint')
 assert len(w)==42 and w.new.sum()==8 and (w.S100_overall>w.IFN_overall).all()
 tag(1,102,'C','Myeloid weight')
 a=ax(13,109,43,26.5)
 xx=np.arange(1,43)
 a.axvspan(34.5,43,fc='#E8F1F7',lw=0)
 a.vlines(xx,w.IFN_overall,w.S100_overall,color='#89A6BA',lw=.85)
 for v,col in [('IFN',violet),('S100',red)]:a.scatter(xx,w[v+'_overall'],s=7,c=col,edgecolor='white',lw=.18,zorder=3)
 a.set(xlim=(0,43),ylim=(.435,.91),xticks=[1,10,20,30,42],yticks=[.5,.6,.7,.8,.9],xlabel='Source group')
 a.text(1,.89,'q '+nice(b.loc['average_gap','q']),va='top',fontsize=9)
 tag(60,102,'D','S100 − IFN weight')
 a=ax(73,109,26.5,26.5)
 a.plot([0,.4],[0,.4],ls='--',color='black',lw=.6)
 for sel,col in [(False,blue),(True,teal)]:
  u=w[w.new==sel];a.scatter(u.gap_ref,u.gap_case,s=16,fc=col,ec='white',lw=.4,zorder=3)
 a.set(ylim=(0,.4),xlim=(0,.4),xticks=[0,.1,.2,.3,.4],yticks=[0,.1,.2,.3,.4],xlabel='Controls',ylabel='Cases')
 a.text(.015,.39,'q = %.3f'%b.loc['gap','q'],va='top')
 tag(111,102,'E','Case–control differences')
 a=ax(134,108.3,35,27.2)
 a.axvline(0,c='black',ls=':',lw=.7)
 a.axhline(2.5,c='#bfced6',lw=.45)
 for i,k in enumerate(['IFN_M','IFN_T','IFN_intensity','S100_M','S100_T','S100_intensity']):
  r=b.loc[k];col=violet if i<3 else red
  a.hlines(i,r.lo,r.hi,color=col,lw=1.35)
  a.scatter(r['mean'],i,s=18,fc=col if r.q<.05 else 'white',ec=col,lw=.85,zorder=4)
  text(182,108.3+(i+.5)*27.2/6,nice(r.q),ha='right')
 text(178,105.1,'q',9,True,'center')
 a.set(xlim=(-.06,.62),xticks=[0,.2,.4,.6],ylim=(5.5,-.5),yticks=range(6),yticklabels=['IFN, M','IFN, T','IFN, mean','S100, M','S100, T','S100, mean'],xlabel='RNA score difference')
 a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
 tag(1,149.8,'F','Bulk expression');tag(113,149.8,'G','IFN minus S100')
 cl=read('F bulk median');dt=read('G full contrasts')
 ids='PF004 PF011 PF001 PF075 PF021 PF036 PF068 PF085 PF071 PF009 PF006'.split()
 names=['IFN','S100','Early response','OSM / HBEGF','Cell stress','CHI3L2','Vascular','IL4I1 / IDO1','Scavenger','Cytotoxicity','Mitosis']
 labs=dt.setting.tolist();assert len(labs)==25
 x,y,w,h=38,169.5,68,76.5
 def bulk(k):return cl.pivot(index='setting',columns='family',values=k).reindex(index=labs,columns=ids)
 heat(x,y,w,h,bulk('median'),bulk('q')<.05)
 for j,s in enumerate(names):text(x+(j+.48)*w/11,y-1.1,s,rotation=61,rotation_mode='anchor')
 for j,k in enumerate(labs):
  text(x-1.2,y+(j+.5)*h/25,k,ha='right')
  if j in [5,10,16,19]:line(1,y+j*h/25,182,y+j*h/25,'#adbfcd')
 dot(2,157);text(4,157,'Site q < 0.05');text(1,163,'Median effect (s.d.)')
 a=ax(120,y,48,h)
 a.set(xlim=(-2.85,2.85),ylim=(24.5,-.5),xticks=[-2,-1,0,1,2],yticks=[])
 a.xaxis.tick_top();a.spines['top'].set_visible(True);a.spines[['left','bottom']].set_visible(False)
 a.axvline(0,c='black',ls='--',lw=.6)
 text(113,165,'n',9,True,'center');text(176,165,'q',9,True,'center')
 text(144,157,'Difference (s.d.)',10,ha='center')
 for i,r in enumerate(dt.itertuples()):
  ky=y+(i+.5)*h/25
  text(113,ky,str(r.sources),ha='center')
  text(182,ky,sci(r.q),9,r.q<.05,'right')
  col=violet if r.mean>0 else red
  a.hlines(i,r.lo,r.hi,color=col,lw=1)
  a.scatter(r.mean,i,s=14,lw=.9,ec=col,fc=col if r.q<.05 else 'white',zorder=3)
 save('Fig3','Cellular distribution of the interferon and S100 responses across diseases')
def forest(a,t,lim,ticks,shade=True):
 n=len(t);a.set_ylim(n-.5,-.5);a.set_xlim(*lim);a.set_xticks(ticks)
 a.axvline(0,c='black',ls=':',lw=.7);a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0,pad=2)
 if shade:a.axhspan(4.5,6.5,color='#eff6fa',lw=0)
 for i,r in enumerate(t.itertuples()):
  color=(blue if i<5 else red) if shade else (teal if r.mean>=0 else violet)
  a.plot([r.lo,r.hi],[i,i],color=color,lw=1.3)
  a.plot(r.mean,i,'o',color=color,ms=4.3)
 a.set_yticks(range(n),t.index)
def draw7():
 start(245)
 rd=lambda s:data('Fig7',s)
 sites=['Skin','Lung','Salivary gland','Synovium','Brain','Intestine','Duodenum']
 short=['Skin','Lung','Gland','Synovium','Brain','Crohn','Celiac']
 tag(1,3.5,'A','Spatial clustering')
 rec=rd('A local clustering').sort_values('q2').set_index('program')
 a=ax(37,10.3,38,63)
 mat=rec[sites]
 blues=CM.from_list('mat',['#ffffff','#8AB6D6',blue])
 pc=a.pcolormesh(np.array(mat),cmap=blues,vmin=0,vmax=.25,edgecolors='white',linewidth=.55)
 a.invert_yaxis();a.set_yticks(np.arange(15)+.5,rec.index);a.set_xticks(np.arange(7)+.5,short,rotation=50,ha='right',rotation_mode='anchor')
 a.tick_params(length=0,pad=2);a.axvline(5,c='black',lw=.85);a.spines[['left','bottom']].set_visible(False)
 for i,j in zip(*np.where(mat.isna())):a.text(j+.5,i+.5,'×',ha='center',va='center')
 text(83,7.8,'q',9,True,'center')
 for j,q in enumerate(rec.q2):text(83,12.4+j*4.2,nice(q),9,q<.05,'center')
 text(2,81,'Δr',10)
 fig.colorbar(pc,cax=ax(9,79.6,23,2.6),orientation='horizontal',ticks=[0,.125,.25],format='%g').ax.tick_params(length=2,pad=1)
 tag(94,3.5,'B','Complement / ECM and fibroblasts')
 s=rd('B fibroblast markers').set_index('tissue').loc[sites]
 s.index=[f'{k} ({n})' for k,n in zip(short,s.n)]
 b=ax(122,10.3,45,25)
 forest(b,s,(-.01,.185),[0,.08,.16]);text(175,7.8,'P',9,True,'center')
 for j,p in enumerate(s.p):text(175,10.3+(j+.5)*25/7,nice(p),ha='center')
 b.set_xlabel('Near − distant r')
 tag(94,49,'C','Matrix and C1Q near fibroblasts')
 m=rd('C component contrast').set_index('tissue').loc[sites];m.index=short
 c=ax(122,55.5,45,25);forest(c,m,(-.045,.072),[-.04,0,.04]);text(175,53,'q',9,True,'center')
 for j,p in enumerate(m.q):text(175,55.5+(j+.5)*25/7,nice(p),ha='center')
 c.set_xlabel('Δr (matrix) − Δr (C1Q)')
 tag(1,94,'D','Spatial associations in paired skin biopsies')
 skin=rd('D paired skin').sort_values('mean')
 assert len(skin)==6
 skin.index=[k.a+'  ×  '+k.b for k in skin.itertuples()]
 g=ax(73,99.5,94,27.5)
 forest(g,skin,(-.071,.046),[-.06,-.03,0,.03],False);text(175,97,'q',9,True,'center')
 for j,p in enumerate(skin.q):text(175,99.5+(j+.5)*27.5/len(skin),nice(p),ha='center')
 g.set_xlabel('Lesional − nonlesional Δr')
 rgb={'PanCK':'#D77A2E','CD45':'#276D9F','Other':'#DEE4EB'}
 frac=CM.from_list('allocation',['#40356A','#9977BC','#DCBFCD','#F28C62','#AD182D'])
 for i,sh in enumerate(['E skin field','F UC field']):
  x=1+i*93
  df=rd(sh)
  tag(x,141,'EF'[i],['Psoriasis, lesional skin','Ulcerative colitis, colectomy'][i])
  for u,title in enumerate(['Protein gates','S100A8 + A9 fraction']):
   l=x+1+u*44
   text(l+20.5,146.5,title,9,False,'center')
   a=ax(l,149.5,41,41)
   a.set(xlim=(0,512),ylim=(512,0),aspect='equal')
   a.axis('off')
   if not u:
    for name in ['Other','CD45','PanCK']:
     sub=df[df.gate==name]
     a.scatter(sub.x_um,sub.y_um,c=rgb[name],s=8.4 if i==0 else 4.1,lw=0)
   else:
    z=df.pair+df.other
    a.scatter(df.x_um,df.y_um,c='#DEE4EB',s=7 if i==0 else 3.6,lw=0)
    use=z>0
    sc=a.scatter(df.x_um[use],df.y_um[use],c=df.pair[use]/z[use],s=8.4 if i==0 else 4.1,cmap=frac,vmin=0,vmax=1,lw=0)
   a.plot([10,110],[537,537],color='black',lw=1.55,clip_on=False,solid_capstyle='butt')
   a.text(132,537,'100 µm',ha='left',va='center')
 for j,(k,label) in enumerate([('PanCK','PanCK high'),('CD45','CD45 high'),('Other','Other')]):
  xx=[4,33,60][j];dot(xx,198.4,rgb[k],1);text(xx+2.2,198.4,label)
 text(88,198.3,'RNA fraction')
 fig.colorbar(sc,cax=ax(113,197.3,40,2.5),ticks=[0,.5,1],format='%g',orientation='horizontal').ax.tick_params(length=1.5,pad=.8)
 dot(159,198.4,rgb['Other'],1);text(161.2,198.4,'No counts')
 tag(1,207.7,'G','S100A8/A9 enrichment by compartment')
 z=rd('G allocation');z=z[z.test=='pair'].set_index('project').loc[study]
 us=rd('G allocation_specimens');us=us[us.test=='pair'].groupby(['project','record']).log2odds.mean().reset_index()
 g=ax(48,214,79,19.5);g.axvline(0,color='black',ls='--',lw=.65)
 g.set(xlim=(-3.1,3.1),ylim=(2.5,-.5),yticks=[0,1,2],yticklabels=['Psoriasis, skin (7)','UC, colectomy (8)','Mixed colon (9)'],xticks=range(-3,4),xticklabels=['0.125','0.25','0.5','1','2','4','8'])
 g.spines['left'].set_visible(False);g.tick_params(axis='y',length=0)
 g.set_xlabel('Odds ratio (PanCK high / CD45 high)')
 text(149,211,'OR (95% CI)',9,True,'center');text(176,211,'q',9,True,'center')
 for i,k in enumerate(study):
  r=z.loc[k];v=us[us.project==k].log2odds.to_numpy()
  assert np.isclose(v.mean(),r.effect) and len(v)==r.n
  y=214+(i+.5)*19.5/3
  g.hlines(i-.10,r.lo,r.hi,color=org[i],lw=1.4)
  g.scatter(r.effect,i-.1,s=21,c=org[i],marker='D',lw=.45,ec='white',zorder=3)
  g.scatter(v,np.full(len(v),i+.22),s=11,ec=org[i],lw=.65,fc='white',zorder=2)
  text(149,y,f'{r.odds_ratio:.2f} ({r.odds_ratio_lo:.2f}–{r.odds_ratio_hi:.2f})',ha='center')
  text(176,y,nice(r.q),ha='center')
 save('Fig7','Spatial clustering of inflammatory programs and cellular localization of S100 transcripts')
def forest2(x,y,w,h,labels,vals,limits,ticks,title,log=False):
 a=ax(x,y,w,h);a.axvline(0,c='black',ls=':',lw=.7)
 n=len(vals)
 for i,(ef,lo,hi,q,c) in enumerate(vals):
  assert limits[0]<lo<=ef<=hi<limits[1]
  a.plot([lo,hi],[i,i],c=c,lw=1.3)
  a.scatter(ef,i,color=c,ec='white',lw=.4,s=29,zorder=3)
  text(x+w+7,y+(i+.5)*h/n,nice(q),9,q<.05,'center')
 text(x+w+7,y-2,'q',9,True,'center')
 a.set(ylim=(n-.5,-.5),yticks=range(n),yticklabels=labels,xlim=limits,xticks=ticks,xlabel=title)
 if log:a.set_xticklabels([f'{2.**i:g}' for i in ticks])
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0,pad=3)
def draw34():
 start(239)
 rd=lambda s:data('SupFig34',s)
 ep=rd('A plotted effects');tests=rd('A tests')
 tag(1,3.6,'A','Bulk effects with full and nonoverlapping gene sets')
 for j,site in enumerate(['Psoriasis, skin','Atopic dermatitis, skin','UC, colon','Sepsis, blood']):
  xx=14.5+42.6*j
  text(xx+18,10,site,10,True,'center')
  sub=ep[ep.setting==site];assert len(sub)>0
  v=sub.pivot(index=['block','idx'],columns='kind',values='delta')
  a=ax(xx,19.4,35.5,23.6)
  a.axhline(0,color='black',ls='--',lw=.65)
  for _,r in v.iterrows():a.plot([0,1],[r.Full,r.Unique],c='#95ADBC',lw=.65,zorder=1)
  for i,k in enumerate(['Full','Unique']):
   u=v[k].dropna()
   a.scatter([i]*len(u),u,s=14,c=violet if u.mean()>0 else red,lw=.25,ec='white',zorder=3)
   a.hlines(u.mean(),i-.16,i+.16,color='black',lw=1.6,zorder=4)
   r=tests[(tests.dx==sub.iloc[0].dx)&(tests.site==sub.iloc[0].site)&(tests.kind==k)].iloc[0]
   assert np.isclose(r['mean'],u.mean()) and r.sources==len(u)
   text(xx+17.75+(i-.5)*19.5,15.7,'q='+sci(r.q),9,r.q<.05,'center')
  a.set(xlim=(-.42,1.42),ylim=(-3,2),xticks=[0,1],xticklabels=['Full','Exclusive'],yticks=[-2,0,2],yticklabels=['−2','0','2'] if j==0 else ['']*3)
  if not j:a.set_ylabel('IFN − S100 (s.d.)')
 tag(1,54,'B','Promoter methylation')
 tag(91,54,'C','Expression of matched genes')
 m=rd('B methylation');z=rd('C crosscheck')
 forest2(32,62,41,33,['SLE, 59250','SLE, 110607','UC, 32146','UC, 42921'],[(r.effect,r.ci_low,r.ci_high,r.q,violet if i<2 else '#398678')for i,r in enumerate(m.itertuples())],(-.044,.06),[-.04,0,.04],'IFN − S100 (Δβ)')
 forest2(131,62,38,33,['SLE, CXG 1','SLE, 298578','UC, CXG 2','UC, CXG 3','UC, 231993','UC, epithelium'],[(r.delta,r.lo,r.hi,r.q,violet if i<2 else '#398678')for i,r in enumerate(z.itertuples())],(-3,3),[-2,0,2],'IFN − S100 (ΔRNA)')
 st=rd('DEF spot values')
 assert len(st)==4961
 cmap=CM.from_list('map',[blue,'#edeff2',red])
 for i,(k,n) in enumerate(zip(['Fibroblast_neighbors','Matrix','C1Q'],['Nearby fibroblast markers','Matrix','C1Q'])):
  tag(1+i*61,111,'DEF'[i],n)
  g=ax(3+i*61,116,55,47);g.set_aspect('equal');g.axis('off')
  sc=g.scatter(st.x,-st.y,s=5.3,c=st[k],cmap=cmap,vmin=-2,vmax=2,linewidth=0,marker='h')
  g.margins(.015)
 fig.colorbar(sc,cax=ax(75,165,48,2.4),orientation='horizontal',ticks=[-2,-1,0,1,2]).ax.tick_params(length=1.5,pad=1)
 text(54,166,'Spot z score')
 tag(1,179,'G','Individual S100 transcripts')
 tag(110,179,'H','Paired skin biopsies')
 vals=[];labs=[];v=rd('G allocation')
 for i,k in enumerate(study):
  for t in ['S100A8','S100A9']:
   r=v[(v.project==k)&(v.test==t)].iloc[0]
   vals.append((r.effect,r.lo,r.hi,r.q,org[i]));labs.append(['Skin','UC','Mixed colon'][i]+', '+t)
 forest2(39,187,52,39,labs,vals,(-3.25,3.25),[-3,-1,0,1,3],'Odds ratio (PanCK high / CD45 high)',True)
 a=ax(126,187,51,39)
 sites=rd('GH allocation_specimens');v=sites[(sites.test=='pair')&(sites.project==study[0])].pivot(index='record',columns='group_code',values='log2odds')
 assert len(v)==7
 a.axhline(0,lw=.7,ls='--',color='black')
 for r in v.itertuples():
  a.plot([0,1],[r.NL,r.LS],lw=1.05,color='#7088A0',zorder=1)
  a.scatter([0,1],[r.NL,r.LS],s=28,c=[blue,red],edgecolor='white',lw=.5,zorder=2)
 q=rd('H paired_site').set_index('test').loc['pair','q']
 a.text(.03,.99,'q = %.3f'%q,transform=a.transAxes,va='top')
 a.set(xlim=(-.25,1.25),xticks=[0,1],xticklabels=['Nonlesional','Lesional'],ylabel='S100A8/A9 odds ratio',ylim=(-1,5),yticks=[0,1,2,3,4],yticklabels=['1','2','4','8','16'])
 save('SupFig34','Gene panels, promoter methylation and spatial distribution of inflammatory responses')
if __name__=='__main__':draw3();draw7();draw34()
