# Run in the discovery directory. No pooling across studies, no imputation.
suppressPackageStartupMessages({library(data.table);library(matrixStats);library(edgeR);library(limma)})
setDTthreads(2)
options(stringsAsFactors=FALSE,warn=1)
out='results';tmp=Sys.getenv('HIMO_CACHE','work')
dir.create(out,showWarnings=FALSE)
wr=function(x,path)fwrite(x,path,sep='\t',quote=FALSE,na='',compress=if(grepl('[.]gz$',path))'gzip' else 'none')
rd=function(p)fread(p,sep='\t',quote='',colClasses='character',na.strings=NULL,data.table=FALSE,check.names=FALSE)
plan=rd('design/analyses.tsv'); meta=rd('design/samples.tsv')
ref=rd('design/gene_reference.tsv')
mapping=rd('annotation/array_map.tsv.gz')
isunique=function(x)!(duplicated(x)|duplicated(x,fromLast=TRUE))
ens=ref[nzchar(ref$EnsemblGeneID)&isunique(ref$EnsemblGeneID)&isunique(ref$Symbol),]
genes=ref$Symbol[isunique(ref$Symbol)]
robustz=function(x){r=mad(x);if(!is.finite(r)||r<1e-9) rep(0,length(x)) else (x-median(x))/r}
qc=function(x,raw,s,nf,lib,dir){
 stopifnot(ncol(x)==nrow(s),all(is.finite(x)),all(colSds(x)>0))
 idx=head(order(rowVars(x),decreasing=TRUE),min(nrow(x),2000L))
 v=x[idx,,drop=FALSE];cc=cor(x);diag(cc)=NA
 med=colMedians(cc,na.rm=TRUE);corr=colMaxs(cc,na.rm=TRUE)
 stopifnot(!any(corr>1-1e-12))
 v=v-rowMeans(v); eg=eigen(crossprod(v),symmetric=TRUE)
 var=eg$values/sum(eg$values);pcs=sweep(eg$vectors[,1:3,drop=FALSE],2,sqrt(pmax(0,eg$values[1:3])),'*')
 qcflag=robustz(med)< -4 | apply(abs(apply(pcs,2,robustz))>5,1,any)
 if(!all(is.na(lib)))qcflag=qcflag | robustz(log2(lib))< -4
 stats=data.frame(job=s$job,sample_id=s$sample_id,subject=s$subject,arm=s$arm,time=s$time,treatment=s$treatment,
 raw_features=nrow(raw),tested_features=nrow(x),library_total=lib,TMM=nf,
 median_normalized=colMedians(x),IQR_normalized=colIQRs(x),median_r=med,max_r=corr,
 PC1=pcs[,1],PC2=pcs[,2],PC3=pcs[,3],PC1_var=var[1],PC2_var=var[2],review=as.integer(qcflag))
 wr(stats,file.path(dir,'sample_qc.tsv'))
 return(sum(qcflag))
}
# Median of probes within a sample. All probes must map to the same active gene.
collapse=function(x,symbols){
 sp=split(seq_along(symbols),symbols)
 n=lengths(sp)
 y=x[vapply(sp,function(i)i[1],integer(1)),,drop=FALSE];rownames(y)=names(sp)
 two=which(n==2)
 if(length(two))y[two,]=(y[two,,drop=FALSE]+x[vapply(sp[two],function(i)i[2],integer(1)),,drop=FALSE])/2
 for(i in which(n>2)) y[i,]=colMedians(x[sp[[i]],,drop=FALSE])
 y
}
make=function(job){
 cfg=plan[plan$job==job,];s=meta[meta$job==job,];mode=cfg$model;tech=cfg$technology
 cat('RUN',job,format(Sys.time()),'\n')
 dir=file.path(out,job);dir.create(dir,showWarnings=FALSE)
 mat=fread(file.path(tmp,paste0(cfg$file_id,'.tsv')),sep='\t',quote='',header=TRUE,colClasses=list(character=1),check.names=FALSE,na.strings=c('NA','null','NaN'))
 stopifnot(all(s$column %in% names(mat)),!anyDuplicated(s$column))
 cols=s$column
 raw=as.matrix(mat[,..cols],rownames=NULL)
 rownames(raw)=mat$feature;colnames(raw)=s$sample_id;rm(mat)
 stopifnot(!anyDuplicated(rownames(raw)),is.numeric(raw),all(is.finite(raw)),min(colSds(raw))>0)
 a=startsWith(tech,'GPL')
 lib=nf=rep(NA_real_,nrow(s))
 ids=rownames(raw)
 if(a){
  mp=mapping[mapping$platform==sub('_linear','',tech),]
  stopifnot(!anyDuplicated(mp$probe_id),setequal(ids,mp$probe_id))
  mm=mp[match(ids,mp$probe_id),]
  keep=mm$status=='unique'&nzchar(mm$symbol);sym=mm$symbol
  x=raw[keep,,drop=FALSE]
  if(tech=='GPL570_linear'){stopifnot(min(x)>=0,max(x)>500);x=log2(x+1)}
  e=collapse(x,sym[keep]);e=e[rowVars(e)>1e-12,,drop=FALSE];sy=rownames(e)
  wr(data.frame(feature=ids,symbol=sym,reason=mm$status,kept=keep&sym%in%sy),file.path(dir,'features.tsv.gz'))
 }else{
  stopifnot(min(raw)>=0,all(colSums(raw)>0))
  if(tech!='ESTIMATE')stopifnot(all(abs(raw-round(raw))<1e-6))
  if(tech=='SYMBOL'){sym=ids;sym[!sym%in%genes]=NA_character_}else{
   sym=ens$Symbol[match(sub('[.][0-9]+$','',ids),ens$EnsemblGeneID)]}
  sym[!isunique(sym)]=NA_character_
  lib=colSums(raw)
  g=interaction(s$arm,s$time,drop=TRUE)
  y=DGEList(counts=raw)
  keep=filterByExpr(y,group=g)
  y=calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method='TMM')
  nf=y$samples$norm.factors
  e=cpm(y,log=TRUE,prior.count=2)
  sy=sym[keep]
  wr(data.frame(feature=ids,symbol=sym,reason=ifelse(is.na(sym),'mapping_unresolved','unique'),kept=keep),file.path(dir,'features.tsv.gz'))
 }
 stopifnot(length(sy)==nrow(e),!anyDuplicated(na.omit(sy)))
 nflag=qc(e,raw,s,nf,lib,dir)
 saveRDS(list(expression=e,feature=rownames(e),symbol=sy,samples=s,scale=if(a)'log2_signal' else 'TMM_log2_CPM_prior2',configuration=cfg),file.path(dir,'normalized.rds'),compress='gzip')
 cat('QC',job,nrow(e),sum(!is.na(sy)),nflag,'\n')
 if(mode=='site'){
  # Equal patient contribution even if multiple sites per phenotype.
  k=paste(s$subject,s$arm);ks=unique(k)
  val=t(rowsum(t(e),k,reorder=FALSE)/as.numeric(table(factor(k,levels=ks))))
  s=s[match(ks,k),];e=val;colnames(e)=ks
  stopifnot(all(table(s$subject,s$arm)==1))
 }
 fits=list()
 test=function(model,design,terms,index=seq_len(nrow(s))){
  sub=s[index,,drop=FALSE]
  stopifnot(nrow(design)==length(index),qr(design)$rank==ncol(design),nrow(design)>ncol(design),all(terms %in% colnames(design)))
  wr(data.frame(input=if(mode=='site')colnames(e)[index] else sub$sample_id,design,check.names=FALSE),file.path(dir,paste0(model,'_design.tsv.gz')))
  if(a){
   obj=e[,index,drop=FALSE]
  }else{
   yy=y[,index,keep.lib.sizes=TRUE]
   if(length(index)!=nrow(s))yy=calcNormFactors(yy)
   obj=voom(yy,design,plot=FALSE)
  }
  fit=eBayes(lmFit(obj,design),robust=TRUE,trend=a)
  for(nm in terms){
   cf=fit$coefficients[,nm];se=fit$stdev.unscaled[,nm]*sqrt(fit$s2.post)
   p=fit$p.value[,nm];bh=p.adjust(p,'BH');delta=qt(.975,fit$df.total)*se
   stopifnot(all(is.finite(cf)),all(is.finite(p)),all(is.finite(se)),all(is.finite(delta)))
   d=data.frame(feature=rownames(e),symbol=sy,effect=cf,se=se,lo=cf-delta,hi=cf+delta,t=fit$t[,nm],df=fit$df.total,p=p,fdr=bh,avg_expr=fit$Amean)
   d=d[order(d$p,d$feature),];cid=paste(job,nm,sep='__')
   wr(d,file.path(dir,paste0(nm,'.tsv.gz')))
   fits[[cid]]<<-data.frame(contrast=cid,job=job,term=nm,model=model,n_fit_columns=nrow(design),n_model_units=length(unique(sub$subject)),n_test=nrow(d),mapped=sum(!is.na(sy)),n_up=sum(bh<.05&cf>0),n_down=sum(bh<.05&cf<0),n_effect=sum(bh<.05&abs(cf)>=.5),flags=nflag)
   cat('FIT',job,nm,nrow(design),nrow(d),'\n')
  }
 }
 if(mode%in%c('cross','oral','airway','skin')){
  case=as.numeric(s$arm=='case')
  X=cbind(intercept=1,case_control=case)
  terms='case_control'
  if(mode%in%c('oral','airway','skin')){
   stopifnot(all(s$sex%in%c('M','F')))
   X=cbind(X,male=as.numeric(s$sex=='M'))
   if(mode!='skin')X=cbind(X,age=as.numeric(s$age)-mean(as.numeric(s$age)))
   if(mode=='oral'){
    X=cbind(X,gingivitis_control=as.numeric(s$arm=='gingivitis'),batchB=as.numeric(s$batch=='B'))
    terms=c(terms,'gingivitis_control')
   }
  }
  test('between',X,terms)
 }
 if(mode%in%c('site','ra','ps','uc')){
  pat=function(d){z=model.matrix(~0+factor(d$subject));colnames(z)=paste0('person',seq_len(ncol(z)));z}
  P=pat(s)
  if(mode=='site'){
   test('paired_site',cbind(P,affected_reference=as.numeric(s$arm=='case')),'affected_reference')
  }else{
   stopifnot(all(table(s$subject,s$time)==1),all(tapply(s$arm,s$subject,function(x)length(unique(x)))==1))
   if(mode=='ra'){
    post=as.numeric(s$time=='post')
    test('paired',cbind(P,post_pre=post),'post_pre')
    ix=which(s$same_joint=='1');stopifnot(length(ix)==86)
    test('same_site',cbind(pat(s[ix,]),same_joint=post[ix]),'same_joint',ix)
    test('arms',cbind(P,certolizumab=post*(s$arm=='certolizumab'),etanercept=post*(s$arm=='etanercept')),c('certolizumab','etanercept'))
   }
   if(mode=='uc'){
    post=as.numeric(s$time=='6');drug=as.numeric(s$arm=='golimumab')
    test('interaction',cbind(P,placebo=post,time_by_drug=post*drug),c('placebo','time_by_drug'))
    test('arms',cbind(P,golimumab=post*drug,placebo=post*(1-drug)),'golimumab')
    f=rd('evidence/uc_cel_stems.tsv');stem=f$cel_stem[match(s$sample_id,f$sample_id)]
    Z=model.matrix(~factor(stem))[, -1,drop=FALSE]
    test('stem_check',cbind(P,post,stem_adjusted=post*drug,Z),'stem_adjusted')
   }
   if(mode=='ps'){
    X=P;terms=c()
    for(arm in c('adalimumab','ustekinumab'))for(wk in c('1','12')){
     terms=c(terms,paste0(arm,'_week',wk));X=cbind(X,as.numeric(s$arm==arm&s$time==wk))}
    colnames(X)=c(colnames(P),terms)
    test('paired_by_drug',X,terms)
   }
  }
 }
 wr(rbindlist(fits),file.path(dir,'contrasts.tsv'))
 cat('DONE',job,'\n')
}
args=commandArgs(trailingOnly=TRUE)
for(job in args){make(job);gc()}
capture.output(sessionInfo(),file='logs/session_R.txt')
