#!/usr/bin/env Rscript
# Build only the two requested analysis figures. Invoke from any working directory.
argv <- commandArgs(trailingOnly=FALSE)
script <- sub("^--file=", "", grep("^--file=",argv,value=TRUE)[1])
if (!is.na(script)) setwd(dirname(dirname(normalizePath(script))))
source("scripts/HiMOHub_palette.R")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
stopifnot(dir.exists("report"), capabilities("cairo"))
fread0 <- function(p) fread(p,sep="\t",quote="",header=TRUE,na.strings=c("NA",""),
                            colClasses=if (grepl("programs.tsv$",p) && !grepl("recurrent",p)) c(disease_id="character") else NULL)
family <- "Liberation Sans"
pal <- himohub_palette
ink <- "#1C3145"
dark <- "#3B5365"
gray <- "#51687C"
gray2 <- "#6A7E8D"
line <- "#D6E0E6"
pale <- "#F4F7F9"
white <- "#FFFFFF"
blue <- pal$categorical[8]
purple <- pal$categorical[1]
red <- pal$categorical[13]
teal <- pal$categorical[5]
alpha <- function(z,a) adjustcolor(z,alpha.f=a)
qfmt <- function(q) {
 stopifnot(q>0,is.finite(q))
 if (q>=.001) return(sprintf("%.3f",q))
 exponent <- floor(log10(q))
 sup <- chartr("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹",as.character(exponent))
 sprintf("%.2f × 10%s",q/10^exponent,sup)
}
minus <- function(x) sub("^-","\u2212",x)
num <- function(x,d=2) minus(formatC(x,digits=d,format="f"))
ci <- function(z) sprintf("%s  [%s, %s]", num(z$effect),num(z$lo),num(z$hi))
lx <- function(x,y,v,sz=18,c=ink,b=FALSE,a=0,angle=0) {
 text(x,y,v,adj=c(a,.5),col=c,font=if(b)2 else 1,srt=angle,cex=sz*.06)
}
ln <- function(x,y,X,Y,c=line,w=1,l=1) segments(x,y,X,Y,col=c,lwd=w,lty=l)
box0 <- function(x,y,X,Y,c=white,bd=NA,w=1) rect(x,y,X,Y,col=c,border=bd,lwd=w)
dot <- function(x,y,r,c,bd=NA,w=1) {
 phi <- seq(0,2*pi,length.out=49)
 polygon(x+r*cos(phi),y+r*sin(phi),col=c,border=bd,lwd=w)
}
panel <- function(x,y,n,s,sz=23) {
 lx(x,y,n,sz+5,ink,TRUE)
 lx(x+34,y+1,s,sz,ink,TRUE)
}
head0 <- function(title,subtitle) {
 lx(38,38,title,34,ink,TRUE)
 lx(39,76,subtitle,20,dark)
 ln(39,101,1561,101,ink,1.3)
}
figure <- function(base,h,draw) {
 for(ext in c("pdf","png")){
  fn <- file.path("report",paste0(base,".",ext))
  if(ext=="pdf") cairo_pdf(fn,width=16,height=h/100,pointsize=12,family=family,bg="white",fallback_resolution=300)
  else ragg::agg_png(fn,width=16,height=h/100,units="in",res=300,pointsize=12,background="white")
  par(mai=rep(0,4),xaxs="i",yaxs="i",family=family,ps=12,lend=1,xpd=NA)
  plot.new()
  plot.window(xlim=c(0,1600),ylim=c(h,0))
  draw()
  dev.off()
 }
}

# One representative comparison per lineage and organ system, selected upstream.
# Restrict display to the exact membership of all cross-system recurrence tests.
pr <- fread0("analysis/programs.tsv")
rec <- fread0("analysis/recurrent_programs.tsv")
stopifnot(!anyDuplicated(rec[,.(lineage,program)]))
repkeys <- rec[,.(contrast=strsplit(contrasts,"|",fixed=TRUE)[[1]]),by=.(program,lineage)]
p <- merge(repkeys,pr[level=="broad"],by=c("contrast","lineage","program"))
p[,sys:=substr(disease_id,1,2)]
systems <- c("01","02","03","06","08")
gene_sets <- c("Myeloid","IFN","MHCII","Chemokines","Cytotoxic","Cycle","ECM","Barrier")
program_names <- c("Myeloid","Interferon","MHC II","Chemokines","Cytotoxicity","Cell cycle","Matrix","Barrier")
labels <- c(MonoMac="Mono/macrophages",Epithelial="Epithelial cells",T="T cells",NK="NK cells",B="B cells",
            Plasma="Plasma cells",DC="Dendritic cells",Mast="Mast cells",Endothelial="Endothelial cells",
            Fibroblast="Fibroblasts",Mural="Mural cells")
lin <- names(labels)
col_lineage <- unname(pal$cell_type[c("Myeloid cells","Epithelial cells","T","NK","B cells","Plasma cells",
                                       "Myeloid cells","Mast cells","Endothelial cells","Fibroblasts","Mural cells")])
col_lineage[7] <- pal$categorical[15]
stopifnot(nrow(p)==sum(rec$systems), all(p$sys%in%systems), !anyDuplicated(p[,.(program,lineage,sys)]),
          setequal(lin,unique(p$lineage)),setequal(gene_sets,unique(p$program)),nrow(rec[p_bh<.05])==2,
          all(rec[p_bh<.05,program]=="Myeloid"),setequal(rec[p_bh<.05,lineage],lin[1:2]),
          all.equal(rec$p_bh,p.adjust(rec$p,"BH"))==TRUE)
checked <- p[,.(nsys=.N,sets=uniqueN(genes)),by=.(program,lineage)]
checked <- merge(checked,rec,by=c("program","lineage"))
stopifnot(all(checked$nsys==checked$systems),all((checked$sets==1)==checked$fixed_members))
# Validate the full directional recurrence and Q test calculations before drawing.
independent <- p[,{
 D <- vapply(c(1,-1),function(sign) {
  u <- ifelse(sign*effect>0,p/2,1-p/2)
  2*(.N-1)*sort(u)[2]
 },numeric(1))
 wt <- 1/se^2
 q0 <- if(uniqueN(genes)==1) pchisq(sum(wt*(effect-weighted.mean(effect,wt))^2),.N-1,lower.tail=FALSE) else NA_real_
 .(rec_p=min(1,D),Qp=q0)
},by=.(program,lineage)]
independent[,rec_q:=p.adjust(rec_p,"BH")]
independent[is.finite(Qp),Qq:=p.adjust(Qp,"BH")]
ck <- merge(independent,rec,by=c("lineage","program"))
stopifnot(all.equal(ck$rec_q,ck$p_bh,tolerance=1e-8)==TRUE,
          all.equal(ck$Qq,ck$heterogeneity_p_bh,tolerance=1e-8)==TRUE,
          all.equal(p.adjust(pr$p,"BH"),pr$bh,tolerance=1e-8)==TRUE)
expected <- c(SLE_blood="01", CD_ibdverse="02",IPF_lung_geo="03",AD_skin="06",PD_gum="08")
myl <- p[program=="Myeloid"&lineage%in%lin[1:2]]
stopifnot(all(myl$sys==unname(expected[myl$contrast])),
          all(myl[lineage=="MonoMac",n_genes]==8),
          all(myl[lineage=="Epithelial",n_genes]==ifelse(myl[lineage=="Epithelial",sys]=="02",7,8)))
ng <- nrow(rec)
nh <- sum(!is.na(rec$heterogeneity_p_bh))
nsig <- sum(rec$heterogeneity_p_bh<.05,na.rm=TRUE)
ramp <- grDevices::colorRamp(c(blue,"#9FC7E0","#FBFBF9","#F6B88E",red),space="Lab")
shade <- function(t) rgb(ramp((pmax(-2.5,pmin(2.5,t))+2.5)/5),maxColorValue=255)

drawPrograms <- function(){
 head0("Inflammatory gene programs across five organ systems",
       sprintf("Only two of %d tests showed recurring increases. Both involved the myeloid inflammation program, in epithelial cells and in the monocyte/macrophage lineage.",ng))
 panel(38,137,"A","Program score differences by lineage and system")
 panel(1210,137,"B","Effect heterogeneity")
 xx <- 223
 step <- 119
 xh <- 1245
 dh <- 41.8
 y0 <- 242
 dy <- 31.6
 lx(39,205,"Cell lineage",18,dark,TRUE)
 for(j in seq_along(gene_sets)){
  x <- xx+(j-1)*step
  lx(x+54,179,program_names[j],16.7,dark,TRUE,.5)
  ln(x,197,x+108,197,line,1.2)
  lx(x+(1:5-.5)*21.6,211,1:5,15.1,gray,TRUE,.5)
  lx(xh+(j-1)*dh-5,217,program_names[j],15.3,dark,TRUE,0,44)
 }
 for(i in seq_along(lin)){
  y <- y0+(i-1)*dy
  box0(39,y-9,46,y+9,col_lineage[i])
  lx(55,y,labels[i],16.8,ink,i<3)
  if(i%%2==0)box0(1222,y-15.3,1560,y+15.3,pale)
  for(j in seq_along(gene_sets)){
   x <- xx+(j-1)*step
   z <- p[lineage==lin[i]&program==gene_sets[j]]
   r <- rec[lineage==lin[i]&program==gene_sets[j]]
   for(k in seq_along(systems)){
    w <- z[sys==systems[k]]
    x0 <- x+(k-1)*21.6
    if(!nrow(w)){
     box0(x0,y-14.3,x0+20.3,y+14.3,"#E7EDF1")
     ln(x0+5,y+5,x0+15.3,y-5,"#B2C1CB",1.1)
    }else{
     box0(x0,y-14.3,x0+20.3,y+14.3,shade(w$effect))
     if(w$bh<.05)dot(x0+10.2,y,3.7,ink,white,.6)
    }
   }
   if(!nrow(r))next
   if(r$p_bh<.05)box0(x-2,y-15.4,x+109,y+15.4,NA,ink,2.2)
   kx <- xh+(j-1)*dh
   if(is.na(r$heterogeneity_p_bh)){
    ln(kx-4.2,y-4.2,kx+4.2,y+4.2,gray2,1.6)
    ln(kx-4.2,y+4.2,kx+4.2,y-4.2,gray2,1.6)
   }else if(r$heterogeneity_p_bh<.05)dot(kx,y,7,purple)
   else dot(kx,y,5.6,white,gray2,1.45)
  }
 }
 ln(1201,164,1201,576,line,1.2)
 lx(39,600,"Systems",17.5,ink,TRUE)
 system_titles <- c("Immune / rheumatic","Gastrointestinal","Respiratory","Skin","Oral")
 for(i in 1:5){
  cx <- c(145,380,598,782,884)[i]
  lx(cx,600,i,17.8,ink,TRUE)
  lx(cx+20,600,system_titles[i],17.8,dark)
 }
 lx(39,642,"Score difference",17.5,ink,TRUE)
 steps <- seq(-2.5,2.5,length.out=151)
 box0(195+1.8*(0:150),630,197+1.8*(0:150),645,shade(steps))
 lx(c(195,330,466),662,c("≤−2.5","0","≥2.5"),15.5,dark,FALSE,.5)
 dot(520,640,3.7,ink)
 lx(534,640,"Individual q < 0.05",17,dark)
 box0(711,630,736,650,white,ink,2)
 lx(747,640,"Recurring increase",17,dark)
 box0(929,630,948,650,"#E7EDF1")
 ln(934,645,944,635,"#9BADBA",1.2)
 lx(958,640,"No estimate shown",17,dark)
 dot(1235,597,6.7,purple)
 lx(1251,597,sprintf("Q test q < 0.05 (%d of %d)",nsig,nh),17,ink,TRUE)
 dot(1235,625,5.5,white,gray2,1.45)
 lx(1251,625,"Q test q ≥ 0.05",17,dark)
 ln(1230,649,1240,659,gray2,1.55)
 ln(1230,659,1240,649,gray2,1.55)
 lx(1251,654,"Different genes retained",17,dark)
 ln(39,690,1560,690,line,1.5)
 panel(38,725,"C","Myeloid inflammation scores in the two lineages with recurring increases")
 lx(1559,725,"Adjusted difference and 95% CI",18,gray,FALSE,1)
 for(a in 1:2){
  x <- c(39,823)[a]
  l0 <- lin[a]
  z <- p[lineage==l0&program=="Myeloid"]
  r <- rec[lineage==l0&program=="Myeloid"]
  box0(x,756,x+7,782,col_lineage[a])
  lx(x+17,769,c("Monocytes and macrophages","Epithelial cells")[a],22,ink,TRUE)
  lx(x+737,769,sprintf("Recurrence q = %.3f",r$p_bh),18,purple,TRUE,1)
  lx(x,811,"Disease and tissue",16,gray,TRUE)
  lx(x+290,811,"Case / ref.",16,gray,TRUE,.5)
  lx(x+367,811,"Genes",16,gray,TRUE,.5)
  lx(x+731,811,"Estimate",16,gray,TRUE,1)
  fx <- function(u) x+408+(u+1)/5*235
  for(t in -1:4){
   lx(fx(t),811,minus(t),15.5,gray,FALSE,.5)
   ln(fx(t),827,fx(t),1000,if(t==0)gray else line,if(t==0)1.6 else 1,if(t==0)2 else 1)
  }
  for(i in 1:5){
   yy <- 845+(i-1)*34
   w <- z[sys==systems[i]]
   if(!nrow(w)){
    lx(x,yy,"Sjögren’s, labial gland",17,gray)
    lx(x+329,yy,"No score available",16.5,gray,FALSE,.5)
    next
   }
   stopifnot(w$lo > -1,w$hi < 4)
   nm <- c("Lupus, blood","Crohn’s disease, ileum","Pulmonary fibrosis, lung","Atopic dermatitis, skin","Periodontitis, gingiva")[i]
   lx(x,yy,nm,17.1,ink)
   lx(x+290,yy,paste(w$n1,"/",w$n0),17,dark,FALSE,.5)
   lx(x+367,yy,w$n_genes,17,dark,FALSE,.5)
   ln(fx(w$lo),yy,fx(w$hi),yy,dark,2.1)
   ln(fx(c(w$lo,w$hi)),yy-4,fx(c(w$lo,w$hi)),yy+4,dark,1.45)
   dot(fx(w$effect),yy,5.7,col_lineage[a],ink,1)
   lx(x+731,yy,num(w$effect),17.4,ink,TRUE,1)
  }
  lx(x,1028,if(a==1)sprintf("All five systems used the same eight genes. Q test q = %s.",qfmt(r$heterogeneity_p_bh))
     else "The ileum score used seven genes. The other scores used eight. No Q test.",16.9,dark)
 }
 ln(800,758,800,1044,line)
 ln(39,1063,1560,1063,ink,1.1)
 lx(39,1089,"Each score averages donor log₂(CPM + 1) across retained genes. Positive differences indicate higher scores in cases. One comparison represents each lineage per system.",16.4,dark)
 lx(39,1116,sprintf("BH correction covered %s individual tests, %d recurrence tests and %d Q tests separately. Recurrence requires a common direction in at least two systems.",format(nrow(pr),big.mark=","),ng,nh),16.4,dark)
 lx(39,1143,sprintf("Panel A shows %d estimates for combinations tested in at least two systems. Blank fields in B indicate no recurrence test. Counts in C are donors.",nrow(p)),16.4,dark)
}
figure("fig1_programs",1172,drawPrograms)

# Rebuild donor distributions and verify all coefficients and intervals shown.
target <- "Goblet cells bottom villus"
dat <- fread0("ibd/subset.tsv.gz")
s <- fread0("ibd/sensitivity.tsv")
eff <- fread0("ibd/effects.tsv.gz")[gene=="SORBS1" & subtype==target]
joint <- fread0("ibd/consistent.tsv")
stopifnot(nrow(s)==20,all(s$subtype==target),all(s$gene=="SORBS1"),nrow(eff)==4,
          !anyDuplicated(dat[,.(donor,cell_type)]),all(abs(joint$bh-p.adjust(joint$p,"BH"))<1e-10))
j0 <- joint[gene=="SORBS1" & subtype==target]
stopifnot(nrow(j0)==2)
for (rr in j0$reference) {
 t0 <- eff[reference==rr]
 stopifnot(nrow(t0)==2,all(t0$effect<0),abs(j0[reference==rr,p]-max(t0$p))<1e-12)
}
arms <- c("control","uninflamed","inflamed")
armnames <- c("Healthy","Uninflamed","Inflamed")
coh <- c("Discovery","Replication")
g <- dat[,.(total=sum(cells),n=sum(cells[cell_type==target]),lib=sum(umi[cell_type==target]),
            gene_count=sum(SORBS1[cell_type==target])),by=.(donor,arm,cohort,agebin,sex)][total>=100]
stopifnot(!anyDuplicated(g$donor),all(g$arm%in%arms),all(g$sex%in%c("male","female")))
g[,prop:=100*n/total]
g[n>=20&lib>=10000,expr:=log2(1+1e6*gene_count/lib)]
for (i in seq_len(nrow(s))){
 w <- s[i]
 d <- g[cohort==w$cohort & arm%in%c("inflamed",w$reference)]
 if(w$test!="proportion") d <- d[is.finite(expr)]
 if(w$test=="cell50") d <- d[n>=50]
 y <- if(w$test=="proportion") d$prop else d$expr
 if(w$test=="rank") y <- (rank(y)-.5)*100/length(y)
 x <- cbind(1,d$arm=="inflamed",d$agebin,d$sex=="male")
 if(w$test=="depth") x <- cbind(x,log2(d$lib/d$n))
 fit <- lm.fit(x,y)
 H <- solve(crossprod(x),t(x))
 se <- sqrt(sum((fit$residuals*H[2,]/(1-colSums(H*t(x))))^2))
 b <- fit$coefficients[2]
 de <- qt(.975,fit$df.residual)*se
 stopifnot(sum(x[,2])==w$n1,sum(!x[,2])==w$n0,abs(b-w$effect)<1e-7,abs(w$lo-(b-de))<1e-7,abs(w$hi-(b+de))<1e-7)
 if(w$test=="main")stopifnot(abs(eff[cohort==w$cohort&reference==w$reference,effect]-b)<1e-7)
}
# Dots and quartile boxes use disjoint space. A common radius is fitted once.
spread <- function(yy,r,width=32.5){
 gp <- r*2+.37
 candidates <- c(0,as.vector(rbind(-1,1)%*%t(seq_len(floor(width/(gp*.24)))))*gp*.24)
 x <- rep(NA_real_,length(yy))
 for(i in order(yy)){
  v <- which(is.finite(x)&abs(yy[i]-yy)<gp)
  ok <- rep(TRUE,length(candidates))
  for(k in v)ok <- ok & (candidates-x[k])^2+(yy[i]-yy[k])^2>=gp^2
  if(!any(ok))return(NULL)
  x[i] <- candidates[which(ok)[1]]
 }
 x
}
can_place <- function(yy){
 for(r in seq(3.8,1.3,by=-.05))if(!is.null(spread(yy,r)))return(r)
 stop('Unable to place all donor points')
}
ptcols <- pal$groups
edges <- c("#326891","#A75D1B","#AA392B")
xxArm <- function(i,j,m) c(39,824)[m]+c(57,405)[i]+(j-.5)*108
yyVal <- function(z,m) if(m==1)461-256*(z-3)/6.5 else 461-256*z/22
# Enforce common marker size across the entire top row.
minR <- min(sapply(1:2,function(m){
 min(unlist(lapply(coh,function(ch)sapply(arms,function(u){
  z <- g[cohort==ch&arm==u]
  v <- if(m==1)z[is.finite(expr),expr] else z$prop
  can_place(yyVal(v,m))
 }))))
}))
swarm <- function(m){
 x0 <- c(39,824)[m]
 panel(x0,137,LETTERS[m],c("Expression in the annotated goblet cell subtype","Proportion of retained cells in this subtype")[m],22.5)
 ticks <- if(m==1) 3:9 else seq(0,20,5)
 for(y in ticks){
  py <- yyVal(y,m)
  ln(x0+52,py,x0+732,py,line)
  lx(x0+40,py,if(m==1)y else paste0(y,"%"),16.5,gray,FALSE,1)
 }
 ln(x0+391,169,x0+391,516,line,1.5)
 for(i in 1:2){
  lx(xxArm(i,2,m),177,coh[i],20,ink,TRUE,.5)
  for(j in 1:3){
   cells <- g[cohort==coh[i]&arm==arms[j]]
   v <- if(m==1)cells[is.finite(expr),expr] else cells$prop
   yy <- yyVal(v,m)
   stopifnot(all(yy>205 & yy<461))
   x <- xxArm(i,j,m)
   xx <- x-12+spread(yy,r=minR)
   bx <- x+34
   stopifnot(length(xx)==length(v),max(xx)+minR<bx-8)
   symbols(xx,yy,circles=rep(1,length(yy)),inches=minR/100,bg=ptcols[j],fg=edges[j],lwd=.65,add=TRUE)
   q <- yyVal(quantile(v,c(.25,.5,.75)),m)
   stopifnot(q[1]>q[2],q[2]>q[3])
   box0(bx-8,q[1],bx+8,q[3],alpha(ptcols[j],.33),dark,1.4)
   ln(bx-8.6,q[2],bx+8.6,q[2],ink,2.7)
   lx(x,485,armnames[j],16.3,ink,TRUE,.5)
   lx(x,509,paste0("n = ",length(v)),16.5,dark,FALSE,.5)
  }
 }
 if(m==1)lx(x0+7,335,"log₂(CPM + 1)",17.5,gray,TRUE,.5,90)
}
refname <- c("Healthy controls","Uninflamed CD")
rown <- c(730,765,811,846)
rowfac <- expand.grid(ch=coh,ref=arms[1:2],stringsAsFactors=FALSE)
drawForest <- function(m){
 base <- if(m==1)397 else 998
 scale <- if(m==1)c(-2,0.25) else c(-3,2.25)
 ticks <- if(m==1)seq(-2,0,.5) else seq(-3,2)
 fx <- function(x)base+(x-scale[1])/diff(scale)*300
 lx(base+255,660,c("SORBS1 difference, log₂(CPM + 1)","Difference in cell share, percentage points")[m],
    18.7,ink,TRUE,.5)
 lx(base+449,695,"Estimate  [95% CI]",16.7,gray,TRUE,.5)
 for(t in ticks){
  lx(fx(t),695,minus(format(t,trim=TRUE)),15.8,gray,FALSE,.5)
  ln(fx(t),712,fx(t),865,if(t==0)gray else line,if(t==0)1.7 else 1,if(t==0)2 else 1)
 }
 for(k in 1:4){
  y <- rown[k]
  idx <- if(k<=2)1 else 2
  v <- s[cohort==rowfac$ch[k]&reference==rowfac$ref[k]&test==c("main","proportion")[m]]
  stopifnot(nrow(v)==1,v$lo>=scale[1],v$hi<=scale[2])
  ln(fx(v$lo),y,fx(v$hi),y,dark,2.3)
  ln(fx(c(v$lo,v$hi)),y-4.4,fx(c(v$lo,v$hi)),y+4.4,dark,1.35)
  dot(fx(v$effect),y,6.6,ptcols[idx],ink,1.25)
  lx(base+449,y,ci(v),17.3,ink,FALSE,.5)
 }
}
drawIBD <- function(){
 head0("SORBS1 expression in ileal goblet cells in Crohn’s disease",
       "Inflamed ileum showed lower expression than uninflamed ileum in both cohorts. Both 95% CIs for the difference in cell proportions included zero.")
 swarm(1)
 swarm(2)
 ln(799,127,799,521,line,1.4)
 lx(39,548,"Each dot represents one donor. Boxes show medians and interquartile ranges. Different donors contributed inflamed and uninflamed Crohn’s disease (CD) samples.",17.2,dark)
 ln(39,572,1561,572,line,1.45)
 panel(38,605,"C","Inflamed CD relative to each reference group")
 lx(1559,606,"Adjusted for age band and sex with HC3 standard errors",18.5,gray,FALSE,1)
 for(k in seq_len(4)){
  y <- rown[k]
  lx(39,y,refname[if(k<=2)1 else 2],18,ink,k%%2==1)
  lx(217,y,rowfac$ch[k],18,dark)
 }
 lx(39,695,"Reference",16.7,gray,TRUE)
 lx(217,695,"Cohort",16.7,gray,TRUE)
 ln(39,788,1561,788,line)
 drawForest(1)
 drawForest(2)
 ln(964,647,964,865,line,1.5)
 ln(39,889,1561,889,line,1.45)
 panel(38,924,"D","Expression sensitivity analyses")
 lx(1559,925,"Parentheses give donor counts for the 50-cell threshold (inflamed / reference)",18.5,gray,FALSE,1)
 xc <- c(280,417,555,690,842,979,1117,1252)
 for(i in 1:2){
  w <- xc[(i-1)*4+1:4]
  lx(mean(w),967,coh[i],19.5,ink,TRUE,.5)
  ln(w[1]-61,989,w[4]+61,989,line,1.6)
  lx(w,1011,c("Main","Add depth","≥50 cells","Rank (pp)"),17.4,gray,TRUE,.5)
 }
 lx(39,1011,"Reference",17.4,gray,TRUE)
 lx(1452,1011,"Joint q",17.4,purple,TRUE,.5)
 for(i in 1:2){
  y <- c(1050,1092)[i]
  if(i==1)box0(39,y-20,1561,y+20,pale)
  box0(39,y-12,45,y+12,ptcols[i])
  lx(55,y,refname[i],18,ink,TRUE)
  for(j in 1:2)for(k in 1:4){
   a <- s[cohort==coh[j]&reference==arms[i]&test==c("main","depth","cell50","rank")[k]]
   celltext <- if(k==3) sprintf("%s  (%d/%d)",num(a$effect),a$n1,a$n0) else num(a$effect)
   lx(xc[(j-1)*4+k],y,celltext,if(k==3)17.3 else 18.5,ink,k==1,.5)
  }
  q <- j0[reference==arms[i],bh]
  lx(1452,y,qfmt(q),18.5,purple,TRUE,.5)
 }
 ln(766,952,766,1111,line)
 ln(1345,952,1345,1111,line)
 ln(39,1127,1561,1127,ink,1)
 lx(39,1154,"IBDverse labels this subtype “Goblet cells bottom villus”. Donors need ≥100 retained cells. Expression also requires ≥20 subtype cells and ≥10,000 subtype UMIs.",16.7,dark)
 lx(39,1180,"Depth adjusts for log₂ mean UMIs per subtype cell. The 50-cell threshold changes the donor set. Rank measures differences in percentile points (pp).",16.7,dark)
 lx(39,1206,sprintf("Joint q uses the larger main P value for concordant effects, with BH correction over %s tests. Discovery and replication are cohorts within IBDverse.",format(nrow(joint),big.mark=",")),16.7,dark)
}
figure("fig2_sorbs1",1235,drawIBD)
