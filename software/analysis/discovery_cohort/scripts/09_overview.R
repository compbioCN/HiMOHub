#!/usr/bin/env Rscript
# Rebuild from discovery tables. Run from discovery_cohort with Rscript scripts/09_overview.R.
suppressPackageStartupMessages(library(grid))
source("scripts/HiMOHub_palette.R")
tab=function(path)read.delim(path,check.names=FALSE,stringsAsFactors=FALSE)
univ=tab("results/discovery_universe.tsv.gz")
panel=tab("design/frozen_panel.tsv")
cov=tab("results/coverage.tsv")
jobs=tab("design/analyses.tsv")
eff=tab("results/score_effects.tsv")
corstats=subset(tab("results/skin_blood_correlation.tsv"),panel=="score")
changes=tab("results/skin_blood_changes.tsv")
hits=subset(univ,iut_bh<.05)
hits=hits[order(hits$iut_p,hits$symbol),]
hm=as.matrix(hits[,paste0(c("UC_colon","RA_synovium","PSO_lesion"),"_effect")])
inPanel=hits$symbol%in%panel$symbol
arms=c("adalimumab","ustekinumab"); drugs=c("Adalimumab","Ustekinumab")
ob=c("PD_RNA","PD_RNA_2","PD_sites","PD_replace")
oc=c("PSO_tx_skin","PSO_tx_repeat","PSO_tx_blood")
byname=function(names){
 stopifnot(!anyDuplicated(eff$contrast),all(names%in%eff$contrast))
 eff[match(names,eff$contrast),]
}
b=byname(paste0(ob,"__",rep(c("case_control","affected_reference"),each=2)))
cc=byname(paste0(rep(oc,each=2),"__",arms,"_week12"))
covn=function(j)cov$n_found[match(j,cov$job)]
corstats=corstats[match(arms,corstats$arm),]
stopifnot(nrow(hits)==5,sum(inPanel)==3,nrow(panel)==101,
          all(inPanel==hits$candidate),max(abs(hm))<=2.5,identical(b$family=="sensitivity",c(FALSE,FALSE,FALSE,TRUE)),
          nrow(changes)==sum(corstats$n),!anyDuplicated(changes$subject),
          all(cc$n1[1:2]==corstats$n),all(cc$n1[5:6]==corstats$n),
          all(covn(oc)[1:2]==nrow(panel)),all(covn(ob)[3:4]==nrow(panel)),
          all(cc$lo> -12 & cc$hi<2),all(cc$q_family[5:6]>.05),all(b$lo> -2 & b$hi<14),
          all(changes$skin> -8 & changes$skin<10),all(changes$blood> -3 & changes$blood<2.5))
for(i in 1:2){
 d=changes[changes$arm==arms[i],]
 stopifnot(nrow(d)==corstats$n[i],abs(cor(d$skin,d$blood,method="spearman")-corstats$rho[i])<1e-10)
}
P=himohub_palette$categorical
blue=P[8]; purple=P[1]; teal=P[5]; red=P[13]
drugcol=c(blue,purple); sym=c(21L,23L)
ink="#132E40"; grey="#476071"; guide="#D7E3EA"; light="#F0F5F8"; dim="#8092A1"
font="Liberation Sans"; W=1224;H=804
u=function(v)unit(v,"native")
txt=function(x,y,z,size=12,col=ink,face=1,just="left",rot=0){
 grid.text(z,x=u(x),y=u(H-y),just=c(just,"centre"),rot=rot,
           gp=gpar(fontfamily=font,fontsize=size,fontface=face,col=col))
}
line=function(x,y,x2,y2,col=guide,lwd=1,lty=1){
 grid.segments(u(x),u(H-y),u(x2),u(H-y2),gp=gpar(col=col,lwd=lwd,lty=lty,lineend="butt"))
}
box=function(x,y,w,h,fill){
 grid.rect(x=u(x),y=u(H-y),width=u(w),height=u(h),just=c("left","top"),gp=gpar(col=NA,fill=fill))
}
pt=function(x,y,fill,pch=21,sz=12,edge="white",lwd=.9,alpha=1){
 grid.points(x=u(x),y=u(H-y),pch=as.integer(pch),size=unit(sz,"pt"),gp=gpar(fill=fill,col=edge,lwd=lwd,alpha=alpha))
}
headpanel=function(x,y,id,name,sub){
 txt(x,y,id,22,blue,2)
 txt(x+31,y,name,18.5,ink,2)
 txt(x,y+28,sub,12.6,grey)
}
nfmt=function(n)format(n,big.mark=",",trim=TRUE)
num=function(z,d=2)sub("^-","−",sprintf(paste0("%.",d,"f"),z))
ci=function(obj)sprintf("%s  [%s, %s]",num(obj$estimate),num(obj$lo),num(obj$hi))
scale1=function(a,b,lo,hi)function(z)a+(z-lo)/(hi-lo)*(b-a)
forest=function(data,y,x1,x2,limits,ticks,top,btm,right,color,shape,open=rep(FALSE,length(y))){
 trans=scale1(x1,x2,limits[1],limits[2])
 at=trans(ticks)
 line(at,top,at,btm,guide,.75)
 line(trans(0),top,trans(0),btm,grey,1.15,2)
 line(x1,btm,x2,btm,dim,.95)
 txt(at,btm+14,num(ticks,0),11.3,grey,just="centre")
 a=trans(data$lo);b=trans(data$hi);m=trans(data$estimate)
 line(a,y,b,y,color,2.4)
 line(a,y-4,a,y+4,color,1.6);line(b,y-4,b,y+4,color,1.6)
 pt(m,y,ifelse(open,"white",color),shape,ifelse(b-a < 20,8,12),ifelse(open,color,"white"),ifelse(open,2,1))
 txt(right,y,ci(data),12.4,ink,1,"right")
}
paint=function(){
 grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,H)))
 line(611,18,611,375);line(611,411,611,783)
 line(31,393,1192,393)
 # A. The directional conjunction and the separate panel selection are distinct.
 headpanel(31,32,"A","Concordant expression in three diseases",
 sprintf("Five of %s genes met the directional intersection–union test (IUT) threshold of q < 0.05.",nfmt(nrow(univ))))
 x=c(172,282,392);y=130+(0:4)*36
 txt(33,98,"Gene",12.3,grey,2)
 txt(x,89,c("Ulcerative colitis","Rheumatoid arthritis","Psoriasis"),10.5,ink,2,"centre")
 txt(x,105,c("Colon","Synovium","Skin"),11.2,grey,1,"centre")
 txt(c(485,556),98,c("IUT q","In score"),12.3,grey,2,"centre")
 colors=colorRampPalette(c(blue,"#F8FBFC",red))(501)
 for(i in 1:5){
   txt(33,y[i],hits$symbol[i],14,ink,4)
   box(x-54,y[i]-17,108,34,colors[round(hm[i,]*100)+251])
   txt(x,y[i],num(hm[i,]),13.3,ifelse(hm[i,]< -1.7,"white",ink),2,"centre")
   txt(485,y[i],num(hits$iut_bh[i],4),12.7,ink,1,"centre")
   txt(556,y[i],if(inPanel[i])"Yes" else "No",12.8,if(inPanel[i])blue else grey,if(inPanel[i])2 else 1,"centre")
 }
 txt(33,315,"Case minus control, log₂ fold change",12.4,grey,2)
 grid.raster(as.raster(matrix(colors,nrow=1)),x=u(386),y=u(H-315),width=u(168),height=u(11),interpolate=TRUE)
 txt(c(302,386,470),332,c("−2.5","0","+2.5"),10.8,grey,1,"centre")
 txt(33,345,"Three genes also met the separate criteria for the 101-gene candidate score.",12.2,ink)
 txt(33,361,"Selection required concordant effects, q < 0.05 and |log₂ fold change| ≥ 0.5 in each study.",11.7,grey)
 txt(33,377,"No gene retained IUT q < 0.05 in all seven analyses omitting one synovial control at a time.",11.7,grey)
 # B. Case versus control RNA-seq and paired sites are shown separately.
 headpanel(639,32,"B","Candidate score in periodontitis",
 "RNA-seq compares cases with controls. Arrays compare paired affected and reference sites.")
 txt(640,96,"Study",12,grey,2);txt(768,96,"Sample size",11.8,grey,2,"centre")
 txt(924,96,"Score difference",12,grey,2,"centre");txt(1193,96,"Estimate [95% CI]",12,grey,2,"right")
 line(640,109,1193,109)
 yy=c(132,176,222,273)
 box(637,250,559,45,light)
 ids=sub(".*/","",jobs$project[match(ob,jobs$job)])
 txt(640,yy-8,ids,12.8,ink,2)
 txt(640,yy+9,c("RNA-seq","RNA-seq","Paired sites","Sensitivity only"),11.2,grey)
 txt(768,yy,c(paste(b$n1[1:2],"vs",b$n0[1:2]),paste(b$n1[3:4],"pairs")),12,ink,1,"centre")
 line(640,198,1193,198)
 forest(b,yy,830,1021,c(-2,14),c(0,4,8,12),114,301,1193,c(blue,blue,teal,grey),c(21,21,22,22),c(FALSE,FALSE,FALSE,TRUE))
 txt(639,338,"GSE10334 replaces GSE16134 in a sensitivity analysis. Participants may overlap.",12.2,ink)
 txt(639,356,sprintf("The RNA-seq scores used %d and %d of 101 genes, respectively. Arrays covered all 101.",covn(ob)[1],covn(ob)[2]),11.6,grey)
 txt(639,373,"GSE173078 estimates adjust for age, sex and batch. Panels B and C use HC3 standard errors.",11.6,grey)
 # C. Paired changes, within each drug group.
 headpanel(31,428,"C","Score change at week 12 in psoriasis",
 "Paired score differences within each treatment group, calculated as week 12 minus baseline.")
 txt(32,488,"Tissue and cohort",12,grey,2);txt(180,488,"Pairs",12,grey,2,"centre")
 txt(317,488,"Mean change",12,grey,2,"centre");txt(584,488,"Estimate [95% CI]",12,grey,2,"right")
 line(31,500,584,500)
 yy=c(520,545,584,609,648,673)
 line(31,c(564,628),584,c(564,628))
 txt(32,c(532,596,660)-8,c("Lesional skin","Lesional skin","Whole blood"),13,ink,2)
 txt(32,c(532,596,660)+10,c("PSORT-D","PSORT-R","PSORT-D"),11.5,grey)
 txt(180,yy,cc$n1,12,ink,1,"centre")
 forest(cc,yy,212,422,c(-12,2),c(-12,-8,-4,0,2),505,691,584,rep(drugcol,3),rep(sym,3))
 pt(c(42,192),rep(731,2),drugcol,sym,13)
 txt(c(56,206),731,drugs,12.7,drugcol,2)
 txt(32,757,"Skin and blood in PSORT-D come from the same 60 participants. PSORT-R is a second cohort.",11.6,ink)
 txt(32,775,sprintf("Skin scores used all 101 genes. Blood scores used %d. Neither blood change met the 5%% FDR threshold.",covn(oc)[3]),11.6,grey)
 # D. Plot raw paired changes without fitted slopes. Verify rho against the 60 pairs.
 headpanel(639,428,"D","Skin and blood changes at week 1",
 "Each point shows the change from baseline for one PSORT-D participant with both tissues.")
 tx=scale1(692,1001,-8,10);ty=scale1(724,489,-3,2.5)
 xs=seq(-8,10,2);ys=seq(-3,2,1)
 line(tx(xs),489,tx(xs),724,guide,.85);line(692,ty(ys),1001,ty(ys),guide,.85)
 line(tx(0),489,tx(0),724,dim,1.25,2);line(692,ty(0),1001,ty(0),dim,1.25,2)
 line(692,489,692,724,dim);line(692,724,1001,724,dim)
 txt(tx(xs),740,num(xs,0),11.4,grey,1,"centre");txt(681,ty(ys),num(ys,0),11.4,grey,1,"right")
 txt(847,765,"Change in lesional skin score",12.6,ink,2,"centre")
 txt(648,605,"Change in whole blood score",12.6,ink,2,"centre",90)
 a=match(changes$arm,arms)
 pt(tx(changes$skin),ty(changes$blood),drugcol[a],sym[a],10.8,"white",.75,.87)
 txt(1025,503,"Spearman correlation",13.2,ink,2)
 txt(1025,522,"95% bootstrap CI",11.5,grey)
 for(i in 1:2){
  y=562+98*(i-1)
  pt(1030,y,drugcol[i],sym[i],13)
  txt(1044,y,drugs[i],13.2,drugcol[i],2)
  txt(1025,y+24,sprintf("ρ = %s     n = %d",num(corstats$rho[i],3),corstats$n[i]),13.6,ink,2)
  txt(1025,y+44,sprintf("[%s, %s]",num(corstats$lo[i]),num(corstats$hi[i])),12.4,grey)
 }
 popViewport()
}
dir.create("report",showWarnings=FALSE)
base="report/HiMOHub_bulk_overview"
cairo_pdf(paste0(base,".pdf"),width=W/72,height=H/72,family=font,bg="white",fallback_resolution=300)
paint(); invisible(dev.off())
png(paste0(base,".png"),width=3*W,height=3*H,res=216,type="cairo",bg="white")
paint(); invisible(dev.off())
