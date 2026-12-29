source('scripts/fit.R')
d=fread('methyl/design.tsv',sep='\t',quote='',colClasses=c(disease_id='character'))
src=fread('methyl/extract.tsv');m=fread('methyl/cpg_map.tsv',quote='')
res=list();summ=list()
for(k in unique(d$contrast)){
 b=d[contrast==k];g=as.integer(b$arm)
 stopifnot(min(table(g))>=3,!anyDuplicated(b$sample))
 x=cbind(intercept=1,case=g);cv=c()
 for(e in if(!all(is.na(b$pair)))'pair'else c('batch','sex','age','chip','well')){
  v=b[[e]];if(anyNA(v)||any(v=='')||length(unique(v))<2)next
  if(e=='pair')stopifnot(all(table(v,g)==1))
  f=if(e=='age')matrix(v-mean(v))else model.matrix(~factor(v))[,-1,drop=FALSE]
  xx=cbind(x,f)
  if(qr(xx)$rank==ncol(xx)&&nrow(xx)-ncol(xx)>=3){x=xx;cv=c(cv,e)}
  else if(e%in%c('pair','batch'))stop(k)
 }
 stopifnot(status(x)=='ok')
 f=src$name[match(b$file_id[1],src$file_id)]
 a=fread(file.path('methyl/input',f),na.strings=c('NA','NaN','null','NULL',''),sep='\t',header=TRUE)
 stopifnot(all(b$sample%in%names(a)),!anyDuplicated(a$ID_REF))
 meta=m[match(a$ID_REF,probe)];u=as.matrix(a[,b$sample,with=FALSE]);storage.mode(u)='double'
 take=complete.cases(u)&meta$snp10==0&meta$chr37%in%as.character(1:22)&apply(u,1,sd)>1e-6
 u=u[take,,drop=FALSE];meta=meta[take]
 stopifnot(nrow(u)>100,all(is.finite(u)))
 if(b$scale[1]=='beta')stopifnot(all(u>=0&u<=1))
 fit=eBayes(lmFit(u,x),robust=TRUE)
 se=fit$stdev.unscaled[,2]*sqrt(fit$s2.post)
 y=fit$coefficients[,2];del=qt(.975,fit$df.total)*se;p=fit$p.value[,2]
 z=data.table(contrast=k,probe=meta$probe,gene=meta$gene,region=meta$region,effect=y,se=se,lo=y-del,hi=y+del,p=p,fdr=p.adjust(p,'BH'))
 res[[k]]=z
 if(grepl('^GSE(106648|42861)_',k))cv[cv=='batch']='smoking_status'
 summ[[k]]=data.table(b[1,.(contrast,project,disease_id,tissue,scale,case_label,ref_label,file_id)],n1=sum(g),n0=sum(1-g),adjust=if(length(cv))paste(cv,collapse='+')else 'none',tested=nrow(z),q05=sum(z$fdr<.05),genes=uniqueN(z$gene))
 print(c(k,nrow(z),sum(z$fdr<.05)))
}
out=rbindlist(res);out[,global_bh:=p.adjust(p,'BH')]
wr(out,'methyl/evidence.tsv.gz');wr(rbindlist(summ),'methyl/summary.tsv')
