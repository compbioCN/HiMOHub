suppressPackageStartupMessages({library(data.table);library(grid)})
source('scripts/HiMOHub_palette.R')
setDTthreads(1)
S=fread('analysis/state.tsv',na.strings='',quote='')
C=fread('analysis/composition.tsv',na.strings='',quote='')[scope=='broad']
D=fread('analysis/design.tsv',quote='')
labs=c(AD_paired='Atopic dermatitis · paired skin',CD_paired='Crohn disease · paired ileum',CD_activity='Crohn disease · inflamed vs quiet',
 MYO_subtype='Myocarditis · post-COVID vs other',CD_ibdverse='Crohn disease · inflamed ileum',COPD_lung_geo='COPD · lung',IPF_lung_geo='IPF · lung',
 ERA_blood='Early RA · blood',MASH_liver='MASH · liver',MS_white='Multiple sclerosis · white matter',ADem_cortex='Alzheimer disease · cortex',Park_cortex='Parkinson disease · cortex',
 AD_skin_T='Atopic dermatitis · skin T cells',CD_LP='Crohn disease · ileal immune',CD_EP='Crohn disease · ileal epithelium',CD_stroma='Crohn disease · ileal stroma',
 CD_monocytes='Crohn disease · monocytes',UC_monocytes='Ulcerative colitis · monocytes',RA_Tscm='RA · circulating TSCM',
 Emp_immune='Emphysema · alveolar immune',Emp_nonimmune='Emphysema · alveolar nonimmune')
lineages=c(T='T',B='B',Plasma='Plasma',NK='NK',ILC='ILC',MonoMac='Mono / Mφ',DC='DC',Mast='Mast',Epithelial='Epithelial',Endothelial='Endothelial',Mural='Mural',Fibroblast='Fibroblast',Other_stroma='Other stroma',Melanocyte='Melanocyte',Hepatocyte='Hepatocyte',Cholangiocyte='Biliary',Cardiomyocyte='Cardiac',Astrocyte='Astrocyte',Microglia='Microglia',Neuron='Neuron',OPC='OPC',Oligodendrocyte='Oligodendrocyte',Glia='Other glia')
stopifnot(setequal(names(labs),unique(S$job)),setequal(names(lineages),unique(S$lineage)))
P=himohub_palette;neg=P$categorical[8];pos=P$groups[3];base='#19344C';mute='#465F74';f=grDevices::colorRampPalette(c(neg,'#E8EFF5','#FFFFFF','#F8EAE7',pos))(201)
txt=function(s,x,y,size=9,col=base,b=FALSE,h=0,rot=0)grid.text(s,x,y,hjust=h,rot=rot,gp=gpar(fontfamily='DejaVu Sans',fontsize=size,fontface=if(b)'bold' else 'plain',col=col))
rect=function(x,y,w,h,fill,edge=NA)grid.rect(x,y,w,h,gp=gpar(fill=fill,col=edge,lwd=.4))
dots=function(x,y,b)grid.circle(x,y,unit(1.9,'pt'),gp=gpar(fill=b,col=NA))
draw=function(){
 grid.newpage();txt('HiMOHub     /     BATCH 02     /     CELL ATLAS',.035,.959,10,neg,TRUE)
 txt('Donor-level shifts in cell composition and inflammatory state',.034,.908,20,base,TRUE)
 txt('Each column represents a cell class. Different minimum cell counts apply to the two models.',.035,.86,11,mute)
 J=names(labs);L=names(lineages);yy=seq(.685,.175,length.out=length(J));dy=yy[1]-yy[2]
 for(i in seq_along(J)){
  z=D[job==J[i]];if(i%%2)rect(.501,yy[i],.935,dy,'#F7F9FB')
  txt(labs[i],.035,yy[i],8.6);txt(if(z$role=='paired')paste0(z$n1,' pairs') else paste(z$n1,z$n0,sep=' / '),.233,yy[i],8,mute,FALSE,.5)
 }
 txt('Comparison',.035,.724,9,base,TRUE);txt('Input N',.233,.724,8.4,base,TRUE,.5)
 for(p in 1:2){
  x0=c(.271,.632)[p];w=.33;dx=w/length(L);d=if(p==1)C else S
  cap=c(10,6)[p];title=c('A     Captured fraction  /  percentage points','B     101-gene score  /  signed percentile points')[p]
  txt(title,x0,.818,11,base,TRUE)
  for(j in seq_along(L)){
   x=x0+dx*(j-.5);txt(lineages[j],x,.708,7.4,mute,FALSE,0,65)
   for(i in seq_along(J)){
    a=d[d$job==J[i] & d$lineage==L[j]]
    stopifnot(nrow(a)<=1)
    ok=nrow(a)==1L && a$status=='ok' && is.finite(a$fdr)
    v=if(ok)max(-1,min(1,a$effect/cap)) else 0
    rect(x,yy[i],dx*.93,dy*.91,if(ok)f[101+round(100*v)] else '#E5E9ED',if(ok)'#C5D0D8' else NA)
    if(ok && a$fdr<.05)dots(x,yy[i],if(abs(v)>.74)'white' else base)
   }
  }
  xx=x0+w/2
  for(k in 0:200)rect(xx+(k-100)*.00069,.123,.00084,.011,f[k+1])
  txt(paste0('≤ −',cap),xx-.075,.123,8,mute,FALSE,1);txt(paste0('≥ +',cap),xx+.075,.123,8,mute)
  txt('0',xx,.104,8,mute,FALSE,.5)
 }
 dots(.041,.13,base);txt('q < 0.05',.051,.13,8.5)
 rect(.116,.13,.013,.017,'#E5E9ED');txt('Unavailable or not tested',.128,.13,8.5)
 txt('Input N counts eligible donors before cell-class thresholds. Each paired contrast uses a complete-pair subset per class. Color scales are clipped at their labeled limits.',.035,.073,9,mute)
 txt('Rows 1–4 compare sites or disease subgroups. Rows 9–12 use nuclei. Rows 13–21 use selected fractions, so their shares do not represent the whole tissue.',.035,.045,9,mute)
}
cairo_pdf('report/HiMOHub_cell_atlas.pdf',width=16,height=10.5);draw();dev.off()
png('report/HiMOHub_cell_atlas.png',width=16,height=10.5,units='in',res=160,type='cairo');draw();dev.off()
