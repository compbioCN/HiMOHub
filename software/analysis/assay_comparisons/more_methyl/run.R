source('../scripts/fit.R')
d=fread('design.tsv',sep='\t',quote='',colClasses=c(disease_id='character'))
src=fread('inputs.tsv');m=fread('../methyl/autosome.tsv',quote='')
ix=as.integer(commandArgs(TRUE)[1])
id=src$file_id[ix];f=src$name[ix];summ=list()
stopifnot(!is.na(id),!anyDuplicated(m$probe))
cmd=paste("gzip -cd --",shQuote(file.path(Sys.getenv('SC_CACHE'),f)),"| sed -n '/^!series_matrix_table_begin/,/^!series_matrix_table_end/{ /^!/d; p; }'")
a=fread(cmd=cmd,na.strings=c('NA','NaN','null','NULL',''),sep='\t',header=TRUE,showProgress=FALSE)
stopifnot(!anyDuplicated(a$ID_REF),nrow(a)>50000)
sel=which(a$ID_REF%in%m$probe)
meta=m[match(a$ID_REF[sel],probe)]
for(k in unique(d[file_id==id,contrast])){
 b=d[contrast==k];g=as.integer(b$arm)
 stopifnot(min(table(g))>=3,!anyDuplicated(b$sample))
 x=cbind(intercept=1,case=g);cv=c()
 for(e in if(any(!is.na(b$pair)&nzchar(as.character(b$pair))))'pair'else c('batch','sex','age','chip','well')){
  v=b[[e]];if(anyNA(v)||any(v=='')||length(unique(v))<2)next
  if(e=='pair')stopifnot(all(table(v,g)==1))
  f=if(e=='age')matrix(v-mean(v))else model.matrix(~factor(v))[,-1,drop=FALSE]
  xx=cbind(x,f)
  if(qr(xx)$rank==ncol(xx)&&nrow(xx)-ncol(xx)>=3){x=xx;cv=c(cv,e)}
  else if(e%in%c('pair','batch'))stop(k)
 }
 stopifnot(status(x)=='ok',max(rowSums(qr.Q(qr(x))^2)) < 0.999999)

 stopifnot(all(b$sample%in%names(a)))
 u=as.matrix(a[sel,b$sample,with=FALSE]);storage.mode(u)='double'
 if(b$scale[1]=='beta')stopifnot(mean(u>=0 & u<=1,na.rm=TRUE)>.95)
 take=complete.cases(u)&matrixStats::rowSds(u,na.rm=TRUE)>1e-6
 if(b$scale[1]=='beta')take=take&matrixStats::rowMins(u)>=0&matrixStats::rowMaxs(u)<=1
 u=u[which(take),,drop=FALSE];sy=meta[which(take)]
 stopifnot(nrow(u)>10000,all(is.finite(u)))
 if(b$scale[1]=='beta')stopifnot(all(u>=0&u<=1))
 fit=eBayes(lmFit(u,x),robust=TRUE)
 se=fit$stdev.unscaled[,2]*sqrt(fit$s2.post)
 y=fit$coefficients[,2];del=qt(.975,fit$df.total)*se;p=fit$p.value[,2]
 z=data.table(probe=sy$probe,effect=y,se=se,p=fit$p.value[,2],fdr=p.adjust(fit$p.value[,2],'BH'))
 stopifnot(all(is.finite(z$p)),all(is.finite(z$se)),all(is.finite(z$effect)))
 check=unique(round(seq(1,nrow(u),length.out=50)))
 err=max(abs(qr.coef(qr(x),t(u[check,,drop=FALSE]))[2,]-y[check]))
 stopifnot(is.finite(err),err<1e-7)
 wr(data.table(contrast=k,in_matrix=nrow(a),n_ref=length(sel),n_tested=nrow(u),n_removed=length(sel)-nrow(u),min=min(u),max=max(u),median=median(u[check,]),rank=qr(x)$rank,max_hat=max(rowSums(qr.Q(qr(x))^2)),max_error=err),file.path('models',paste0(k,'.check')))

 wr(z,file.path('models',paste0(k,'.tsv.gz')))
 if(grepl('^GSE(151017)_',k))cv[cv=='batch']='smoking_status'
 if(grepl('^GSE59250_',k))cv[cv=='batch']='sentrix_chip'
 if(grepl('^GSE151278_',k))cv[cv=='batch']='drug'
 if(grepl('^GSE161485_',k))cv[cv=='batch']='cohort'
 summ[[k]]=data.table(b[1,.(contrast,project,disease_id,tissue,scale,case_label,ref_label,file_id)],n1=sum(g),n0=sum(1-g),adjust=if(length(cv))paste(cv,collapse='+')else 'none',tested=nrow(z),q05=sum(z$fdr<.05),tested_annotated=sum(sy$symbol!=""),in_matrix=nrow(a),in_annotation=length(sel),df=fit$df.residual[1])

 print(summ[[k]]);rm(fit,z,u);gc()
}
wr(rbindlist(summ),file.path('models',paste0(ix,'.summary')))
