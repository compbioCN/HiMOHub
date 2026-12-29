suppressPackageStartupMessages({library(data.table);library(grid)})
setDTthreads(1);source('scripts/HiMOHub_palette.R');pal=himohub_palette
rd=function(p)fread(p,sep='\t',quote='',na.strings='',data.table=FALSE)
D=rd('analysis/shared_detail.tsv');S=rd('analysis/shared.tsv');B=rd('bulk/markers.tsv');V=rd('multi/saliva_concordance.tsv');G=rd('bulk/paired_design.tsv')
G=G[G$analysis=='intersection',];C=B[B$symbol=='SLC2A3',];C=C[match(G$contrast,C$contrast),]
stopifnot(nrow(C)==4,all(!is.na(C$effect)))
A=D[D$gene=='STAT1' & D$lineage=='MonoMac',];E=D[D$gene=='SORBS1' & D$lineage=='Epithelial',]
labels=c(SLE_blood='Lupus  /  blood',CD_ibdverse='Crohn disease  /  ileum',IPF_lung_geo='IPF  /  lung',AD_skin='Atopic dermatitis  /  skin',PD_gum='Periodontitis  /  gingiva',SS_gland='Sjögren syndrome  /  gland')
A$lab=labels[A$contrast];E$lab=labels[E$contrast]
C$lab=c('Aphthous ulcers','Psoriasis','Atopic dermatitis','Acne')
A$N=paste(A$n1,A$n0,sep=' / ');E$N=paste(E$n1,E$n0,sep=' / ');C$N=paste(G$n_pairs,'pairs')
ink='#19344C';muted='#466177';pale='#EBF1F5';line='#CCD9E1';blue=pal$categorical[8];red=pal$groups[3];mint=pal$categorical[5]
tx=function(s,x,y,size=10,col=ink,b=FALSE,h=0)grid.text(s,x,y,hjust=h,gp=gpar(fontfamily='DejaVu Sans',fontsize=size,col=col,fontface=if(b)'bold' else 'plain'))
seg=function(x,y,X,Y,col=line,lw=1,lt=1)grid.lines(c(x,X),c(y,Y),gp=gpar(col=col,lwd=lw,lty=lt))
boxx=function(x,y,w,h,col)grid.rect(x,y,w,h,gp=gpar(fill=col,col=NA))
panel=function(id,title,sub){
 tx(id,.01,.943,15,blue,TRUE);tx(title,.073,.943,13,ink,TRUE);tx(sub,.012,.847,9.25,muted)
}
forest=function(x,id,title,sub,lim,ticks,color){
 panel(id,title,sub)
 pos=function(t).45+.338*(t-lim[1])/diff(lim)
 tx('Disease / tissue',.012,.733,9,muted,TRUE);tx(if(id=='C')'Pairs' else 'Case / ref.',.363,.733,8.5,muted,TRUE,.5)
 tx('log₂ difference  (95% CI)',.62,.733,8.6,muted,TRUE,.5);tx('Effect',.843,.733,8.6,muted,TRUE,.5);tx('q',.953,.733,8.6,muted,TRUE,.5)
 seg(.012,.68,.991,.68)
 for(k in ticks)seg(pos(k),.13,pos(k),.67,if(k==0)'#7D93A3' else pale,if(k==0)1.2 else .8,if(k==0)2 else 1)
 for(k in ticks)tx(as.character(k),pos(k),.075,9,muted,FALSE,.5)
 for(j in 1:nrow(x)){
  y=.665-(j-.5)*(.53/nrow(x));rr=x[j,];tx(rr$lab,.012,y,8.65);tx(rr$N,.363,y,8.4,muted,FALSE,.5)
  lo=pos(rr$lo);hi=pos(rr$hi);stopifnot(lo>.405,hi<.812)
  seg(lo,y,hi,y,color,1.7);seg(lo,y-.013,lo,y+.013,color,1.1);seg(hi,y-.013,hi,y+.013,color,1.1)
  grid.circle(pos(rr$effect),y,r=unit(3.05,'pt'),gp=gpar(fill=if(rr$fdr<.05)color else 'white',col=color,lwd=1.6))
  tx(sprintf('%+.2f',rr$effect),.843,y,9,ink,TRUE,.5);tx(if(rr$fdr<.001)'<.001' else sprintf('%.3f',rr$fdr),.953,y,8.7,if(rr$fdr<.05)ink else muted,FALSE,.5)
 }
}
saliva=function(){
 panel('D','Salivary proteins in periodontitis','Two studies. Case contrasts share controls. Visits share ten participants.')
 v=V[V$bh20<.05,];cols=c('aggressive','chronic','month1','month6');stopifnot(nrow(v)==4)
 tx('Protein',.015,.72,9,muted,TRUE);tx('Disease vs healthy',.355,.735,9,ink,TRUE,.5);tx('After therapy vs baseline',.698,.735,9,ink,TRUE,.5)
 tx('SRM units',.355,.67,8.3,muted,FALSE,.5);tx('log₂ LFQ',.698,.67,8.3,muted,FALSE,.5)
 tx('BH q',.95,.718,9,muted,TRUE,.5)
 xs=c(.268,.442,.615,.785)
 for(k in 1:4)tx(c('Aggressive','Chronic','Month 1','Month 6')[k],xs[k],.595,8.6,muted,FALSE,.5)
 for(j in 1:4){
  y=.54-(j-.5)*.102;tx(v$gene[j],.014,y,9.5,ink,TRUE)
  for(k in 1:4){
   z=v[j,cols[k]];boxx(xs[k],y,.162,.09,if(z>0)'#FBE4DE' else '#DFEBF4');tx(sprintf('%+.2f',z),xs[k],y,9.8,if(z>0)'#AB3C28' else blue,TRUE,.5)
  }
  tx(sprintf('%.3f',v$bh20[j]),.95,y,9,ink,FALSE,.5)
 }
 tx('4 of 20 proteins passed BH correction. None passed Holm correction.',.014,.061,8.9,muted)
}
draw=function(){
 grid.newpage();tx('HiMOHub     /     HUMAN INFLAMMATION ATLAS                                             RESEARCH DATA    •    BATCH 02',.039,.956,10,blue,TRUE)
 tx('Inflammatory signals across tissues and cell types',.037,.90,22,ink,TRUE)
 tx('Donor-level RNA comparisons, paired lesions and salivary proteins',.039,.85,11.5,muted)
 seg(.039,.815,.964,.815,ink,1.4)
 for(i in 1:4){
  pushViewport(viewport(x=if(i%%2).26 else .741,y=if(i<3).632 else .29,width=.45,height=.323))
  if(i==1)forest(A,'A','STAT1 in monocytes and macrophages','Higher expression in lupus blood and inflamed ileum.',c(-1.35,2.15),-1:2,blue)
  if(i==2)forest(E,'B','SORBS1 in epithelial cells','Lower estimates in four tissues. Three passed local FDR correction.',c(-2.6,.45),c(-2,-1,0),red)
  if(i==3)forest(C,'C','SLC2A3 in paired lesions','Bulk RNA in lesions compared with unaffected tissue from the same person.',c(-.3,3.55),0:3,mint)
  if(i==4)saliva()
  popViewport()
 }
 seg(.039,.116,.964,.116)
 tx('A–C    Filled points indicate q < 0.05 within each comparison. Bars show 95% confidence intervals. Counts refer to donors or pairs.',.039,.083,9.3,muted)
 tx('D        Post hoc screen across four contrasts. Colors show direction only. Assay units differ and follow-up had no untreated arm.',.039,.05,9.3,muted)
}
cairo_pdf('report/HiMOHub_batch2.pdf',width=14.5,height=9.8);draw();dev.off()
png('report/HiMOHub_batch2.png',width=14.5,height=9.8,units='in',res=165,type='cairo');draw();dev.off()
