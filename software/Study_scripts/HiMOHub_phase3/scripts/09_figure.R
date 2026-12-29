# Run from HiMOHub_phase3. Cohort order and lineages are explicit; estimates come only from result tables.
suppressPackageStartupMessages({library(grid);library(data.table)})
setDTthreads(2)
source("scripts/HiMOHub_palette.R")
A=fread('analysis/composition.tsv')[scope=='broad']
B=fread('analysis/markers.tsv')[symbol=='SLC2A3']
D=fread('bulk/contrasts.tsv')[tissue=='synovium' & grepl('__ra_(healthy|oa)$',contrast)]
D=D[order(group0,project)]
jobs=c('PD_gum','SS_gland','CD_child','CD_ileum','CD_sigmoid','UC_sigmoid','PSO_skin','AD_skin','COPD_lung','COPD_bronchi','CF_lavage','RA_blood','JDM_blood','SLE_blood','MS_B','ASCVD_cortex')
labels=c("Periodontitis","Sjögren syndrome","Crohn disease","Crohn disease","Crohn disease","Ulcerative colitis","Psoriasis","Atopic dermatitis","COPD","COPD","Cystic fibrosis","Rheumatoid arthritis","Juvenile dermatomyositis","Systemic lupus erythematosus","Multiple sclerosis","Atherosclerotic CVD")
tissues=c('Gingiva','Labial gland','Ileal mucosa','Ileum','Sigmoid colon','Sigmoid colon','Skin','Skin','Lung','Bronchus','Lung','Blood','Blood','Blood','Blood, PBMC','Cortex, nuclei')
lineages=c('T','B','Plasma','NK','MonoMac','DC','Neutrophil','Mast','Epithelial','Fibroblast','Endothelial','Mural')
lname=c('T cells','B cells','Plasma','NK cells','Mono / Mac','Dendritic','Neutrophils','Mast cells','Epithelial','Fibroblasts','Endothelial','Mural')
P=himohub_palette$categorical
ink='#152F43';subcol='#496476';grey='#657D8C';pale='#F1F6F9';line='#D4E1E9';white='#FFFFFF';blue=P[8];red=P[13];violet=P[1];teal=P[5]
lc=c(P[c(2,4,6,1,16,15,8,9,13,5,7,10)],'#CDD5DA')
stopifnot(all(jobs%in%A$job),all(jobs%in%B$job),!anyDuplicated(B[,.(job,lineage)]),nrow(D)==7L,all(D$group0==c(rep('healthy',3),rep('osteoarthritis',4))))
W=1560;H=1124;font='Liberation Sans'
u=function(a)unit(a,'native')
tx=function(x,y,z,size=14,color=ink,weight=1,h='left',angle=0)grid.text(z,x=u(x),y=u(H-y),just=c(h,'centre'),rot=angle,gp=gpar(fontfamily=font,fontface=weight,fontsize=size,col=color))
box=function(x,y,w,h,color)grid.rect(u(x),u(H-y),u(w),u(h),just=c('left','top'),gp=gpar(fill=color,col=NA))
ln=function(x,y,x1,y1,color=line,wd=1,style=1)grid.segments(u(x),u(H-y),u(x1),u(H-y1),gp=gpar(col=color,lwd=wd,lty=style,lineend='butt'))
pt=function(x,y,color,r=4.6,shape=21)grid.points(u(x),u(H-y),pch=shape,size=u(r*2),gp=gpar(col=white,fill=color,lwd=.9))
num=function(a,k=2)sub('^-','−',sprintf(paste0('%.',k,'f'),a))
ci=function(e,l,h)paste0(num(e),'  [',num(l),', ',num(h),']')
titlebar=function(x,y,letter,title,sub){
 tx(x,y,letter,22,blue,2);tx(x+30,y,title,19,ink,2);tx(x,y+28,sub,13.8,subcol)
}
ax=function(x,x1,ymin,ymax,ticks,txt=TRUE){
 getx=function(v)x+diff(c(x,x1))*(v-min(ticks))/diff(range(ticks))
 for(t in ticks){
   ln(getx(t),ymin,getx(t),ymax,if(t==0)grey else line,if(t==0)1.6 else .85,if(t==0)2 else 1)
   if(txt)tx(getx(t),ymax+16,num(t,ifelse(all(ticks==round(ticks)),0,1)),12,subcol,h='centre')
 }
 getx
}
forest=function(f,y,z,col,symbol){
 stopifnot(nrow(z)==1L)
 zz=if('score'%in%names(z))z$score else z$effect
 ln(f(z$lo),y,f(z$hi),y,col,2.7)
 ln(f(z$lo),y-4.5,f(z$lo),y+4.5,col,2.1)
 ln(f(z$hi),y-4.5,f(z$hi),y+4.5,col,2.1)
 pt(f(zz),y,col,6,symbol)
}
render=function(){
 grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,H)))
 titlebar(34,32,'A','Cell composition by disease and tissue','Each bar is the mean of donor proportions. Cases appear above controls in each row.')
 titlebar(784,32,'B','SLC2A3 expression in 12 cell lineages','Pseudobulk log₂ fold change, cases minus controls. Rows follow panel A.')
 ln(763,20,763,711);ln(33,720,1527,720)
 tx(34,125,'Disease',14,subcol,2);tx(263,125,'Tissue',14,subcol,2)
 tx(400,105,'Donors',13,subcol,2,'centre');tx(400,125,'Case / Ctrl',12,subcol,1,'centre')
 xb=451;bw=287
 for(z in c(0,25,50,75,100))tx(xb+bw*z/100,125,paste0(z,'%'),12,subcol,h='centre')
 kx=783;cw=59
 for(k in seq_along(lineages)){
   tx(kx+cw*(k-.5)-1,113,lname[k],13.1,ink,2,angle=38)
   box(kx+cw*(k-1)+2,134,cw-4,5,lc[k])
 }
 ln(34,138,743,138)
 pal=colorRampPalette(c(blue,'#FAFCFD',red))(501)
 for(i in seq_along(jobs)){
   j=jobs[i];y=155+(i-1)*31
   if(i%%2==1)box(30,y-14.5,718,29,pale)
   a=A[job==j];b=B[job==j]
   stopifnot(length(unique(a$n1))==1,length(unique(a$n0))==1,!anyDuplicated(a$lineage))
   tx(34,y,labels[i],14,ink,if(i==1)2 else 1)
   tx(263,y,tissues[i],13.7,subcol)
   tx(400,y,paste0(a$n1[1],' / ',a$n0[1]),13,ink,1,'centre')
   for(l in 1:2){
     z=if(l==1)a$mean1 else a$mean0
     w=z[match(lineages,a$lineage)];w[is.na(w)]=0
     stopifnot(abs(sum(z)-100)<1e-6)
     w=c(w,max(0,100-sum(w)))*bw/100
     box(xb+c(0,cumsum(w)[-length(w)]),y+if(l==1)-11 else 1,w,10,lc)
   }
   for(k in seq_along(lineages)){
     v=b[lineage==lineages[k]];x=kx+(k-1)*cw
     if(nrow(v)){
       h=v$effect;fill=pal[251+round(100*h)]
       box(x+1,y-14,cw-2,28,fill)
       sig=v$fdr<.05
       tx(x+cw/2,y,paste0(num(h,2),if(sig)' *' else ''),13.1,if(h < -1.45) white else ink,if(sig)2 else 1,'centre')
     }else box(x+1,y-14,cw-2,28,'#E9EDF0')
   }
 }
 tx(34,659,'Bar colors follow the lineage labels above panel B.',13.7,subcol)
 box(399,653,16,11,lc[13]);tx(423,659,'Other lineages, including neurons and glia',13.7,subcol)
 tx(34,693,'Rows may share controls. Capture and sorting protocols affect the fractions shown.',13.3,subcol)
 grid.raster(as.raster(matrix(pal,nrow=1)),x=u(892),y=u(H-657),width=u(216),height=u(13),interpolate=TRUE)
 tx(c(784,892,1000),681,c('−2.5','0','+2.5'),12.5,subcol,h='centre')
 box(1045,650,19,14,'#E9EDF0');tx(1073,657,'No estimate',13.4,subcol)
 tx(1191,657,'*   BH-adjusted P < 0.05',13.5,ink,2)
 tx(1045,686,'Adjusted across genes within each study and lineage.',13.1,subcol)
 # Two independent scales for expression and cell composition
 titlebar(34,753,'C','Periodontitis in gingiva','Cases minus controls. The v3 subset restricts the same study to one assay chemistry.')
 titlebar(904,753,'D','Synovial expression score in rheumatoid arthritis (RA)','Bulk score differences in percentile points. Sample counts are RA / comparator.')
 ln(882,739,882,1100)
 tx(34,831,'Lineage and subset',13.7,subcol,2)
 tx(199,818,'SLC2A3 log₂ fold change',14,blue,2)
 tx(538,818,'Cell fraction, percentage points',14,violet,2)
 tx(346,843,'Estimate [95% CI]',13.1,subcol,2)
 tx(685,843,'Estimate [95% CI]',13.1,subcol,2)
 ln(34,855,857,855)
 for(i in c(2,4))box(32,864+44*(i-1),825,41,pale)
 fx=ax(198,327,861,1040,c(0,1,2,2.5))
 ff=ax(538,665,861,1040,c(-12,-6,0,6,12))
 for(i in 1:4){
  j=if(i%%2==1)'PD_gum' else 'PD_gum_v3';lin=if(i<=2)'Fibroblast' else 'Neutrophil'
  a=A[job==j & lineage==lin];b=B[job==j & lineage==lin]
  y=884+44*(i-1)
  tx(34,y-7,paste0(lin,'s'),14,ink,2)
  tx(34,y+9,if(i%%2==1)'All eligible donors' else "10x 3′ v3 only",12,subcol)
  forest(fx,y,b,blue,21);forest(ff,y,a,violet,23)
  tx(346,y-7,ci(b$effect,b$lo,b$hi),13.6)
  tx(685,y-7,ci(a$effect,a$lo,a$hi),13.6)
  tx(346,y+10,sprintf("n = %d / %d     q = %.3f",b$n1,b$n0,b$fdr),12.5,subcol)
  tx(685,y+10,sprintf("n = %d / %d     q = %.3f",a$n1,a$n0,a$fdr),12.5,subcol)
 }
 tx(34,1086,'Donor counts are cases / controls. Expression tests require sufficient cells and counts in that lineage.',13,subcol)
 tx(34,1104,'Cell fractions include donors with zero cells of that lineage. q denotes the BH-adjusted P value.',13,subcol)
 # Synovium, deliberately no meta-estimate across shared studies.
 tx(904,818,'Study',13.7,subcol,2);tx(1021,818,'Samples',13.7,subcol,2,'centre')
 tx(1161,818,'Score difference',13.7,subcol,2,'centre');tx(1296,818,'Estimate [95% CI]',13.7,subcol,2)
 tx(1499,818,'Genes',13.7,subcol,2,'centre')
 for(x in c(844,939))box(903,x-11,625,22,pale)
 tx(912,844,'RA versus healthy synovium',13,blue,2);tx(912,939,'RA versus osteoarthritis',13,violet,2)
 for(i in 1:7){
   z=D[i];y=if(i<=3)868+24*(i-1) else 963+24*(i-4)
   if(i==1)fd=ax(1075,1278,858,927,c(-5,0,5,10,15,20,25),FALSE)
   if(i==4)fd=ax(1075,1278,952,1048,c(-5,0,5,10,15,20,25))
   tx(904,y,sub('GEO/','',z$project),13.5)
   tx(1021,y,paste0(z$n1,' / ',z$n0),13,subcol,h='centre')
   forest(fd,y,z,if(i<=3)blue else violet,if(i<=3)21 else 23)
   tx(1296,y,ci(z$score,z$lo,z$hi),13.6)
   tx(1499,y,paste0(z$n_panel,'/101'),12.7,subcol,h='centre')
 }
 tx(904,1086,'Three microarray series share a publication. Some comparisons reuse cases.',13,subcol)
 tx(904,1104,'The score uses the measured subset of the 101 exploratory genes.',13,subcol)
 popViewport()
}
dir.create("report",showWarnings=FALSE)
base='report/HiMOHub_phase3_atlas'
cairo_pdf(paste0(base,'.pdf'),width=W/72,height=H/72,family=font,bg='white',fallback_resolution=300)
render();dev.off()
png(paste0(base,'.png'),width=3*W,height=3*H,res=216,type="cairo",bg="white")
render();dev.off()
