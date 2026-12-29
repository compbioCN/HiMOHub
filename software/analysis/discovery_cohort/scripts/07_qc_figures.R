#!/usr/bin/env Rscript
# Run in discovery_cohort. Rebuild 18 pages from the sample metrics used by 02_models.R.
suppressPackageStartupMessages(library(grid))
source("scripts/HiMOHub_palette.R")
cfg=read.delim("design/analyses.tsv",colClasses="character",check.names=FALSE)
qc=read.delim("results/all_sample_qc.tsv",check.names=FALSE)
meta=read.delim("design/samples.tsv",colClasses="character",check.names=FALSE)
stopifnot(nrow(cfg)==18,!anyDuplicated(cfg$job),setequal(qc$job,cfg$job))
P=himohub_palette$categorical
ink="#152F43"; slate="#496476"; gray="#597383"; rule="#D2E0E8"; pale="#EFF5F8"; alert="#A5322A"
blue=P[8]; purple=P[1]; green=P[5]; orange=P[4]
cols=c(case=blue,control=green,gingivitis=purple,adalimumab=blue,ustekinumab=purple,certolizumab=blue,etanercept=green,golimumab=blue,placebo=green)
namesArms=c(case="Cases",control="Controls",gingivitis="Gingivitis",adalimumab="Adalimumab",ustekinumab="Ustekinumab",certolizumab="Certolizumab",etanercept="Etanercept",golimumab="Golimumab",placebo="Placebo")
title=c(UC_colon="Ulcerative colitis   /   Colon",RA_synovium="Rheumatoid arthritis   /   Synovium",
 PSO_lesion="Psoriasis   /   Lesional and healthy skin",UC_baseline="Ulcerative colitis   /   Baseline colon biopsies",
 CD_rectum="Crohn’s disease   /   Rectum",HS_blood="Hidradenitis suppurativa   /   Whole blood",
 PSO_blood="Psoriasis   /   Whole blood",ASTH_central="Severe asthma   /   Central airway epithelium",
 ASTH_peripheral="Severe asthma   /   Peripheral airway epithelium",
 RA_tx="Rheumatoid arthritis   /   Synovial treatment pairs",UC_tx="Ulcerative colitis   /   Colonic treatment pairs",
 PSO_tx_skin="Psoriasis   /   Lesional skin, PSORT-D",PSO_tx_blood="Psoriasis   /   Whole blood, PSORT-D",
 PSO_tx_repeat="Psoriasis   /   Lesional skin, PSORT-R",PD_RNA="Periodontal health, gingivitis and periodontitis",
 PD_RNA_2="Periodontitis   /   Gingival RNA sequencing",PD_sites="Periodontitis   /   Paired gingival sites",
 PD_replace="Periodontitis   /   Alternative set of paired sites")
notes=c(UC_colon="Flags cluster in controls. Check group separation before excluding any samples. Controls may overlap with GSE207022.",
RA_synovium="Each biopsy contributes one array. Donor identifiers are unavailable. Counts refer to samples.",
PSO_lesion="Only baseline lesions and healthy skin enter this comparison. The expression model adjusts for sex.",
UC_baseline="Baseline UC samples and healthy biopsies only. The paired study on page 11 reuses some of these specimens.",
CD_rectum="Some controls may share a source with GSE206285. Interpret this as a separate comparison only.",
HS_blood="This comparison uses whole blood from 16 patients and 10 controls. Neither arm has a repeated visit.",
PSO_blood="This comparison uses pretreatment blood and healthy controls. Follow-up visits were excluded.",
ASTH_central="Central and peripheral airway subsets share participants. The site-specific models adjust for age and sex.",
ASTH_peripheral="Central and peripheral airway subsets share participants. The site-specific models adjust for age and sex.",
RA_tx="All response levels are included. A sensitivity analysis keeps the 43 pairs with the same joint category.",
UC_tx="The main test compares the change from baseline to week 6 between treatment arms using complete pairs.",
PSO_tx_skin="These participants also contributed whole blood on page 13. Treatment was observational.",
PSO_tx_blood="These participants also contributed skin samples on page 12. Treatment was observational.",
PSO_tx_repeat="PSORT-R is a second skin cohort within the same study. The current analysis uses skin samples only.",
PD_RNA="Both disease groups use the same healthy controls. The expression model adjusts for age, sex and assay batch.",
PD_RNA_2="Only healthy and periodontitis samples enter this comparison. Paired peri-implantitis samples were excluded.",
PD_sites="Repeated affected sites are averaged within person before paired testing. GSE10334 may reuse the same material.",
PD_replace="This is a sensitivity analysis. The subset may overlap with GSE16134 and cannot establish independent replication.")
tech=c(GPL13158="Affymetrix GPL13158",GPL570="Affymetrix GPL570",GPL570_linear="Affymetrix GPL570",SYMBOL="Bulk RNA-seq",ENSEMBL="Bulk RNA-seq",ESTIMATE="Bulk RNA-seq")
registry=c(discovery="DISCOVERY",context="CONTEXT",longitudinal="FOLLOW-UP",replication="WITHIN-STUDY REPLICATION",held_out="HELD-OUT TISSUE",sensitivity="SENSITIVITY CHECK")
W=1040;H=760
font="Liberation Sans"
u=function(v)unit(v,"native")
s=function(x,y,text,size=11,col=ink,face=1,j="left",rot=0){
 grid.text(text,x=u(x),y=u(y),just=c(j,"centre"),rot=rot,gp=gpar(fontfamily=font,fontsize=size,fontface=face,col=col))
}
rect=function(x,y,w,h,col)grid.rect(x=u(x),y=u(y),width=u(w),height=u(h),just=c("left","bottom"),gp=gpar(fill=col,col=NA))
seg=function(x,y,a,b,col=rule,lwd=.9,lty=1)grid.segments(u(x),u(y),u(a),u(b),gp=gpar(col=col,lwd=lwd,lty=lty))
pt=function(x,y,color,size=6,shape=21,alpha=1,edge=NA,lwd=.6)grid.points(u(x),u(y),pch=as.integer(shape),size=unit(size,"pt"),gp=gpar(col=edge,fill=color,alpha=alpha,lwd=lwd))
fmt=function(z)format(z,trim=TRUE,big.mark=",",scientific=FALSE)
metric=function(x,label,number,note,color=ink){
 s(x,624,toupper(label),9.7,slate,2);s(x,598,number,23,color,2);s(x,575,note,10.6,slate)
}
axis1=function(z,x0,x1,pad=.085,n=4){
 rng=range(z);w=diff(rng);if(!is.finite(w)||w==0)w=1
 rng=rng+c(-1,1)*w*pad
 trans=function(w)x0+(w-rng[1])*(x1-x0)/diff(rng)
 tick=pretty(rng,n=n);tick=tick[tick>=rng[1]&tick<=rng[2]]
 list(map=trans,z=tick,at=trans(tick),labels=format(tick,trim=TRUE,scientific=FALSE))
}
dots=function(x,y,cl,shape,flag,sz,alpha){
 ii=order(flag)
 pt(x[ii],y[ii],cl[ii],sz,shape[ii],alpha)
 if(any(flag)){
  pt(x[flag],y[flag],cl[flag],sz,shape[flag],1,"white",.6)
  pt(x[flag],y[flag],NA,sz*1.54,21,1,alert,1.24)
 }
}
robustz=function(x){r=mad(x);if(!is.finite(r)||r<1e-9)rep(0,length(x)) else (x-median(x))/r}
draw=function(i){
 info=cfg[i,]; j=info$job; d=qc[qc$job==j,];n=nrow(d);k=length(unique(d$subject))
 stopifnot(n==as.integer(info$n_input),k==as.integer(info$n_units),!anyDuplicated(d$sample_id),all(d$arm%in%names(cols)))
 seqtype=!all(is.na(d$library_total))
 longitudinal=info$model%in%c("ps","ra","uc")
 flags=d$review==1
 f1=robustz(d$median_r)< -4
 f2=apply(abs(apply(d[,c("PC1","PC2","PC3")],2,robustz))>5,1,any)
 f3=if(seqtype)robustz(log2(d$library_total))< -4 else rep(FALSE,n)
 stopifnot(all(flags==(f1|f2|f3)))
 levelsarm=names(cols)[names(cols)%in%d$arm]
 armtext=namesArms
 if(info$model=="site")armtext[c("case","control")]=c("Affected sites","Reference sites")
 if(j%in%c("PD_RNA","PD_RNA_2"))armtext[c("case","control")]=c("Periodontitis","Healthy")
 if(j=="PD_RNA")levelsarm=c("case","gingivitis","control")
 if(j=="PSO_lesion")armtext[c("case","control")]=c("Lesional skin","Healthy skin")
 if(j=="UC_baseline")armtext[c("case","control")]=c("Baseline UC","Healthy")
 if(j=="RA_synovium")armtext[c("case","control")]=c("End-stage RA","Controls")
 if(longitudinal){
  w=if(info$model=="ra")match(d$time,c("pre","post"))-1L else as.integer(d$time)
  stopifnot(!anyNA(w))
 }else w=rep(0,n)
 times=sort(unique(w));shapes=c(21,24,22)[seq_along(times)];sh=shapes[match(w,times)]
 group=as.integer(factor(d$arm,levels=levelsarm))*100+w
 ord=sort(unique(group));ng=length(ord)
 cl=cols[d$arm];fg=if(any(flags))alert else green
 grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,H)))
 rect(0,H-39,W,39,ink)
 s(36,740,"HiMOHub",16,"white",2);s(130,740,"TRANSCRIPTOMICS     /     SAMPLE QUALITY",10.5,"#BDDCE9",2)
 s(1004,740,paste0(registry[info$role],"       /       ",sprintf("%02d    of    %02d",i,nrow(cfg))),10.8,"white",2,"right")
 s(36,689,title[j],23,ink,2)
 s(1004,689,sub(".*/","",info$project),17,blue,2,"right")
 method=if(seqtype)if(info$technology=="ESTIMATE")"Estimated counts with TMM normalization" else "Gene counts with TMM normalization" else if(info$technology=="GPL570_linear")"dChip signal, log₂(x + 1)" else "Normalized log₂ signal"
 s(36,661,paste(tech[info$technology],method,sep="     ·     "),12,slate)
 s(1004,661,j,11,gray,1,"right")
 rect(36,560,968,85,pale)
 seg(c(254,486,743),573,c(254,486,743),632,"#CDDDE6",1)
 metric(52,"Expression profiles",fmt(n),if(longitudinal)paste0(length(times)," visits per participant") else if(info$model=="site")"Before averaging sites" else "One column per sample")
 label=if(all(meta$basis[meta$job==j]=="specimen"))"Specimen codes" else if(info$unit=="sample")"Sample units" else if(longitudinal||info$model=="site")"Paired participants" else "Participant codes"
 nn=if(info$unit=="sample"||label=="Specimen codes")"Donor counts unverified" else if(info$model=="ra")"Before and after treatment" else if(longitudinal)paste0("Baseline to week ",max(times)) else if(info$model=="site")"Both site types available" else "Within this subset"
 metric(273,label,fmt(k),nn)
 metric(505,"Tested features",fmt(d$tested_features[1]),paste(fmt(d$raw_features[1]),if(seqtype)"input features" else "input probes"))
 metric(762,"Profiles for review",paste0(sum(flags),"   /   ",n),sprintf("%.1f%% of profiles flagged",100*mean(flags)),fg)
 # Legend in fixed positions. Circles, triangles and squares encode visits.
 lx=46
 for(arm in levelsarm){
  pt(lx,537,cols[arm],10);lab=armtext[arm]
  s(lx+12,537,lab,11.5,ink,2)
  lx=lx+as.numeric(convertWidth(grobWidth(textGrob(lab,gp=gpar(fontfamily=font,fontsize=11.5,fontface=2))),"native"))+44
 }
 if(longitudinal){
   for(a in seq_along(times)){
    xx=523+(a-1)*98;pt(xx,537,gray,10,shapes[a])
    s(xx+12,537,if(times[a]==0)"Baseline" else if(info$model=="ra")"Follow-up" else paste("Week",times[a]),11,slate)
   }
 }
 pt(892,537,NA,12,21,1,alert,1.4);s(904,537,"Review flag",11,alert,2)
 seg(36,516,1004,516)
 s(36,492,"A",14,blue,2);s(61,492,"Expression profiles",15,ink,2)
 s(36,470,"PCA uses the 2,000 most variable features within this subset.",11,slate)
 left=95;right=497;bottom=204;top=449
 ax=axis1(d$PC1,left,right,n=6);ay=axis1(d$PC2,bottom,top,n=5)
 seg(ax$at,bottom,ax$at,top,"#E3EBF1",.9);seg(left,ay$at,right,ay$at,"#E3EBF1",.9)
 seg(left,bottom,right,bottom,"#BACDDA");seg(left,bottom,left,top,"#BACDDA")
 s(ax$at,bottom-16,ax$labels,10,slate,j="centre");s(left-9,ay$at,ay$labels,10,slate,j="right")
 s(mean(c(left,right)),bottom-39,sprintf("PC1  (%.1f%%)",d$PC1_var[1]*100),11,slate,2,"centre")
 s(42,mean(c(top,bottom)),sprintf("PC2  (%.1f%%)",d$PC2_var[1]*100),11,slate,2,"centre",90)
 dots(ax$map(d$PC1),ay$map(d$PC2),cl,sh,flags,if(n>300)5.6 else if(n>100)7 else 9,if(n>300).52 else .78)
 seg(520,160,520,502,rule)
 strips=function(vals,heading,sublabel,topy,bty,panel){
  s(540,topy,panel,14,blue,2);s(565,topy,heading,14,ink,2)
  s(540,topy-20,sublabel,10.4,slate)
  top=topy-37;left=688;right=921
  ax=axis1(vals,left,right,pad=.08,n=4)
  seg(ax$at,bty,ax$at,top,"#E3EBF1",.9)
  s(ax$at,bty-14,ax$labels,10,gray,j="centre")
  s(1004,topy-20,"Flags / total",9.6,slate,2,"right")
  ht=(top-bty)/ng
  for(a in seq_along(ord)){
   sel=which(group==ord[a]);f=flags[sel]
   yy=top-(a-.5)*ht;val=vals[sel]
   arm=armtext[d$arm[sel[1]]]
   txt=if(info$model=="ra")paste0(arm,"  ·  ",d$time[sel[1]]) else if(longitudinal)paste0(arm,"  ·  W",w[sel[1]]) else arm
   s(540,yy,txt,10.4,ink)
   s(1004,yy,paste0(sum(f),"  /  ",length(sel)),10.3,if(any(f))alert else slate,2,"right")
   seg(left,yy,right,yy,rule,.85)
   spread=min(12,ht*.27); pos=yy+runif(length(sel),-spread,spread)
   dots(ax$map(val),pos,cl[sel],sh[sel],f,min(6.6,ht*.29),if(length(sel)>80).38 else .66)
   mx=ax$map(median(val));my=min(12,ht*.39)
   seg(mx,yy-my,mx,yy+my,"white",3.7)
   seg(mx,yy-my,mx,yy+my,ink,2.2)
  }
 }
 strips(d$median_r,"Median sample correlation","Pearson r against all other profiles in this subset.",492,356,"B")
 strips(if(seqtype)d$library_total/1e6 else d$median_normalized,
        if(seqtype)"Library size" else "Median expression",
        if(seqtype)"Total counts in millions before feature filtering." else "Median log₂ signal across the tested genes.",319,183,"C")
 seg(36,143,1004,143)
 s(36,125,"Review criteria",12.3,ink,2)
 criterion=paste0("Low correlation   ",sum(f1),"       /       Extreme PC score   ",sum(f2),if(seqtype)paste0("       /       Low library size   ",sum(f3)) else "")
 s(1004,125,criterion,11,slate,2,"right")
 s(36,105,paste0("Scores are centered at the median and scaled by MAD. Flag z scores for median r",if(seqtype)" or log₂ library size" else ""," below −4, or |z| above 5 on PC1–PC3."),10.5,slate)
 s(36,87,"Criteria can overlap. A flag prompts review and does not exclude a profile. Clinical groups may separate in PCA. Dark ticks in B and C mark group medians.",10.5,slate)
 rect(36,26,968,43,pale);rect(36,26,4,43,blue)
 s(53,47,"DESIGN",10.5,blue,2);s(119,47,notes[j],11.2,ink)
 popViewport()
 cat(sprintf("Page %02d  %s  profiles=%d  units=%d  flags=%d\n",i,j,n,k,sum(flags)))
}
set.seed(20261217)
dir.create("report",showWarnings=FALSE)
grDevices::cairo_pdf("report/HiMOHub_QC.pdf",width=W/72,height=H/72,onefile=TRUE,family=font,bg="white",fallback_resolution=220)
for(i in seq_len(nrow(cfg)))draw(i)
invisible(dev.off())
