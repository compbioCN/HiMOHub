# Descriptive, post hoc extension of the fixed discovery score to donor pseudobulks.
source("scripts/02_fit.R")
library(matrixStats)
frozen=rd("scripts/frozen_panel.tsv")
tests=rd("analysis/tests.tsv")
result=list()
for(base in rd('analysis/summary.tsv')$job){
 path=file.path("analysis",base)
 gett=function(name)rd(file.path(path,name))
 m=gett('qc.tsv');s=gett('pseudobulk.tsv');f=gett('features.tsv.gz')
 n=nrow(f);p=nrow(s);sy=f$symbol
 sy[duplicated(sy)|duplicated(sy,fromLast=TRUE)]=NA_character_
 counts=matrix(readBin(file.path(tmp,paste0(base,".bin")),what='integer',size=4,n=n*p,endian='little'),n,p)
 stopifnot(all(colSums(counts)==s$umi))
 for(i in which(tests$job==base & tests$status=="ok" & tests$lineage!='All_captured')){
   v=tests[i,];b=s$donor %in% m$donor[m$kept>=100] & s$lineage==v$lineage & s$cells>=20 & s$umi>=1e4
   b=which(b);b=b[complete_pairs(s[b,],v$adjust)];u=counts[,b,drop=FALSE];org=s[b,];g=org$arm=='case'
   stopifnot(sum(g)==v$n1,sum(!g)==v$n0)
   # Fixed within-contrast rank universe. Exclude features with no counts in any donor.
   keep=!is.na(sy)&rowSums(u)>0
   ix=match(frozen$symbol,sy[keep]);available=which(!is.na(ix))
   flag="poor_coverage";co=rep(NA_real_,5)
   if(length(available)>=.70*nrow(frozen)){
    z=u[keep,,drop=FALSE]
    a=apply(z,2,function(x)rank(x,ties.method="average")[ix[available]])
    score=100*colMeans(((a-.5)/nrow(z)-.5)*frozen$direction[available])
    co=robust(score,org,v$adjust);flag=if(is.na(co[5]))'high_leverage_or_constant' else 'ok'
   }
   result[[length(result)+1]]=data.table(job=base,lineage=v$lineage,n1=v$n1,n0=v$n0,n_genes=sum(keep),n_found=length(available),effect=co[1],se=co[2],lo=co[3],hi=co[4],p=co[5],status=flag)
 }
}
res=rbindlist(result);res[status=='ok',fdr:=p.adjust(p,'BH')]
wr(res,"analysis/state.tsv")
print(res[,.(tested=.N,hits=sum(fdr<.05,na.rm=TRUE)),by=status])
