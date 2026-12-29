suppressPackageStartupMessages({library(data.table); library(matrixStats);library(edgeR);library(limma)})
setDTthreads(1)
options(warn=1)
work=Sys.getenv('HIMO_WORK','work')
base=Sys.getenv("HIMOHUB_DISCOVERY_COHORT","../../discovery_cohort")
panel=fread(file.path(base,'design/frozen_panel.tsv'))
ref=fread(file.path(base,'design/gene_reference.tsv'),colClasses='character',na.strings=NULL)
uq=function(x)!(duplicated(x)|duplicated(x,fromLast=TRUE))
ann=ref[uq(Symbol)]
ens=ref[uq(Symbol)&uq(EnsemblGeneID)&EnsemblGeneID!='']
ar=fread(file.path(work,'array_map.tsv'),colClasses='character')
plan=fread('design.tsv',colClasses='character')
meta=fread(file.path(work,'samples.tsv'),colClasses='character')
src=fread('staged.tsv',colClasses='character')
rz=function(x)if(mad(x)<1e-10)rep(0,length(x)) else (x-median(x))/mad(x)
collapse=function(x,sym){
 sp=split(seq_along(sym),sym)
 z=x[vapply(sp,function(ix)ix[1],integer(1)),,drop=FALSE]
 rownames(z)=names(sp)
 for (h in which(lengths(sp)>1))z[h,]=colMedians(x[sp[[h]],,drop=FALSE])
 z
}
wr=function(x,f)fwrite(x,file.path(work,f),sep='\t',quote=FALSE,na='')
hc3=function(X,v){
 a=solve(crossprod(X)); b=a%*%crossprod(X,v)
 h=rowSums((X%*%a)*X); stopifnot(max(h)<.99999)
 s=drop(v-X%*%b)/(1-h)
 se=sqrt((a%*%crossprod(X*s)%*%a)[2,2])
 df=nrow(X)-ncol(X);ci=se*qt(.975,df)
 c(b[2],se,b[2]-ci,b[2]+ci,2*pt(-abs(b[2]/se),df))
}
load_input=function(g){
 f=file.path(work,paste0(g,".gz"));a=plan[project==paste0("GEO/GSE",g)]$assay[1]=='array'
 fl=src[project==paste0("GEO/GSE",g)]$filename
 sep=if(grepl('[.]csv',fl))',' else '\t'
 con=gzfile(f,'rt');on.exit(close(con))
 lines=readLines(con,warn=FALSE)
 if(g=='102628'){
  which_headers=grep('^GeneID',lines)
  stopifnot(length(which_headers)==2)
  a1=strsplit(lines[which_headers[1]],sep,fixed=TRUE)[[1]]
  a2=strsplit(lines[which_headers[2]],sep,fixed=TRUE)[[1]]
  sel=meta[contrast==paste0('GSE',g,'__contrast')]
  id=as.integer(sel$col)
  stopifnot(all(a1[id]==a2[id]),all(a1[id]!=''))
  lines=lines[-which_headers[2]]
 }
 if(a){
  idx=grep('^!series_matrix_table_begin',lines);ends=grep('^!series_matrix_table_end',lines)
  stopifnot(length(idx)==1,length(ends)==1)
  lines=lines[(idx+1):(ends-1)]
 }
 header=strsplit(lines[1],sep,fixed=TRUE)[[1]]
 if(length(header)+1==length(strsplit(lines[2],sep,fixed=TRUE)[[1]]))header=c('id',header)
 lines[1]=paste(c('id',paste0('s',seq_len(length(header)-1))),collapse=sep)
 tab=fread(text=lines,sep=sep,colClasses=list(character=1),header=TRUE,na.strings=c('null','NA','NaN',''),strip.white=FALSE)
 stopifnot(ncol(tab)==length(header))
 tab
}
model=function(g,z,tab){
 tag=z$contrast;cat("MODEL",tag,"\n")
 ss=meta[contrast==tag]
 idx=as.integer(ss$col)
 raw=as.matrix(tab[,..idx]);rownames(raw)=tab[[1]];colnames(raw)=ss$sample_id
 if(g%in%c('154200','125916')){
   dup=!uq(rownames(raw))
   stopifnot(mean(dup)<0.03)
   if(g=='154200')dup=dup|grepl('^[0-9]+-(Mar|Sep|Dec|Oct|Jan|Feb|Apr|May|Jun|Jul|Aug|Nov)$',rownames(raw))
   cat('AMBIGUOUS_EXCLUDED',tag,sum(dup),'\n')
   raw=raw[!dup,,drop=FALSE]
 }
 if(g=='208303'){
  dup=!uq(rownames(raw));stopifnot(sum(dup)==4,setequal(rownames(raw)[dup],c('01-Mar','02-Mar')))
  raw=raw[!dup,,drop=FALSE]
 }
 stopifnot(is.numeric(raw),ncol(raw)==nrow(ss),!anyNA(rownames(raw)),!anyDuplicated(rownames(raw)), all(colSds(raw,na.rm=TRUE)>0))
 good=rowSums(!is.finite(raw))==0
 nbad=sum(!good);stopifnot(mean(good)>.90)
 raw=raw[good,,drop=FALSE]
 X=cbind(intercept=1,case=as.numeric(ss$arm=='case'))
 if(grepl('age',z$covariates))X=cbind(X,age=as.numeric(ss$age)-mean(as.numeric(ss$age)))
 if(grepl('sex',z$covariates))X=cbind(X,sex=as.numeric(ss$sex=='M'))
 if(grepl('batch',z$covariates))X=cbind(X,model.matrix(~factor(ss$batch))[,-1,drop=FALSE])
 if(grepl('packyears' ,z$covariates))X=cbind(X,packyears=as.numeric(ss$packyears)-mean(as.numeric(ss$packyears)))
 if(z$role=='paired'){
  stopifnot(all(table(ss$pair,ss$arm)==1))
  X=cbind(X,model.matrix(~factor(ss$pair))[,-1,drop=FALSE])
 }
 stopifnot(qr(X)$rank==ncol(X),nrow(X)>ncol(X))
 ids=rownames(raw)
 a=z$assay=='array'
 if(a){
  mp=ar[platform==z$platform];stopifnot(!anyDuplicated(mp$feature))
  sy=mp$symbol[match(ids,mp$feature)]
  hit=which(!is.na(sy))
  x=raw[hit,,drop=FALSE]
  stopifnot(length(hit)>6000)
  if(z$transform=='log2(x+1)'){stopifnot(min(x)>=0,max(x)>100);x=log2(x+1)}
  if(z$transform=='asinh_log2')x=asinh(x)/log(2)
  stopifnot(max(x)<35)
  exp=collapse(x,sy[hit])
  exp=exp[rowVars(exp)>1e-12,,drop=FALSE]
  sy=rownames(exp)
  obj=exp
 }else{
  stopifnot(min(raw)>=0,all(colSums(raw)>0))
  if(z$assay=='counts')stopifnot(all(abs(raw-round(raw))<1e-5))
  if(mean(grepl('^[0-9]+$',ids))<.5 && mean(startsWith(ids,'ENSG'))<.5){sy=ids;sy[!sy%in%ann$Symbol]=NA_character_}
  else if(mean(startsWith(ids,'ENSG'))>=.5)sy=ens$Symbol[match(sub('[.][0-9]+$','',ids),ens$EnsemblGeneID)]
  else sy=ann$Symbol[match(ids,ann$GeneID)]
  sy[!uq(sy)]=NA_character_
  if(z$assay=='normalized'){
   keep=rowSums(raw>=1)>=min(table(ss$arm)) & rowVars(raw)>1e-10
   exp=log2(raw[keep,,drop=FALSE]+1);obj=exp;sy=sy[keep]
  }else{
  y=DGEList(counts=raw);keep=filterByExpr(y,group=ss$arm)
  y=calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
  exp=cpm(y,log=TRUE,prior.count=2);sy=sy[keep]
  obj=voom(y,X,plot=FALSE)
  }
 }
 ok=which(!is.na(sy)&sy!='')
 stopifnot(length(ok)>4000,!anyDuplicated(sy[ok]),all(is.finite(exp)))
 corrs=cor(exp);diag(corrs)=NA_real_
 stopifnot(max(corrs,na.rm=TRUE)<1-1e-12)
 med=colMedians(corrs,na.rm=TRUE)
 v=exp[head(order(rowVars(exp),decreasing=TRUE),2000),,drop=FALSE]
 pcs=eigen(crossprod(v-rowMeans(v)),symmetric=TRUE)$vectors[,1:3,drop=FALSE]
 flag=rz(med)< -4|apply(abs(apply(pcs,2,rz))>5,1,any)
 if(!a)flag=flag|rz(log2(colSums(raw)))< -4
 wr(data.table(sample_id=ss$sample_id,med_cor=med,outlier=as.integer(flag)),paste0(tag,".qc.tsv"))
 fit=eBayes(lmFit(obj,X),robust=TRUE,trend=(a||z$assay=='normalized'))
 cf=fit$coefficients[,2];ses=fit$stdev.unscaled[,2]*sqrt(fit$s2.post);df=fit$df.total
 p=fit$p.value[,2];delta=ses*qt(.975,df)
 stopifnot(all(is.finite(p)),all(is.finite(delta)),all(is.finite(cf)))
 de=data.table(contrast=tag,feature=rownames(exp),symbol=sy,effect=cf,se=ses,lo=cf-delta,hi=cf+delta,p=p,fdr=p.adjust(p,"BH"),avg_expr=fit$Amean)
 ix=match(panel$symbol,sy[ok]);hit=which(!is.na(ix))
 stats=rep(NA_real_,5)
 if(length(hit)>=.7*nrow(panel)&&!z$transform%in%c('source_units','asinh_log2')){
  ranks=apply(exp[ok,,drop=FALSE],2,function(q)rank(q,ties.method='average')[ix[hit]])
  score=100*colMeans(((ranks-.5)/length(ok)-.5)*panel$direction[hit])
  wr(data.table(id=ss$sample_id,score=score),paste0(tag,'.score.tsv'))
  if(z$role=='paired'){
   u=tapply(score,list(ss$pair,ss$arm),mean)
   s=u[,'case']-u[,'control'];error=sd(s)/sqrt(length(s));delta=qt(.975,length(s)-1)*error
   stats=c(mean(s),error,mean(s)-delta,mean(s)+delta,2*pt(-abs(mean(s)/error),length(s)-1))
  }else stats=hc3(X,score)
 }
 z[,':='(n_test=nrow(de),n_mapped=length(ok),n_up=sum(de$fdr<.05&de$effect>0),n_down=sum(de$fdr<.05&de$effect<0),
  n_panel=length(hit),score=stats[1],se=stats[2],lo=stats[3],hi=stats[4],p=stats[5],
  flags=sum(flag),min_median_r=min(med),max_r=max(corrs,na.rm=TRUE),omitted_incomplete_features=nbad)]
 wr(de,paste0(tag,'.de.tsv.gz'))
 wr(z,paste0(tag,'.info.tsv'))
 cat("OK",tag,nrow(de),length(hit),round(stats[1],3),"\n")
}
args=commandArgs(TRUE)
allg=unique(sub('GEO/GSE','',plan$project))
if(length(args)>1)allg=allg[(seq_along(allg)-1)%%as.integer(args[2])==as.integer(args[1])]
if(Sys.getenv('LOAD_ONLY','')!='1')for(g in allg){
 cat("READ",g,"\n")
 current=plan[project==paste0('GEO/GSE',g)]
 if(Sys.getenv('SKIP_DONE','')=='1'){
  current=current[!file.exists(file.path(work,paste0(contrast,'.info.tsv')))]
  if(nrow(current)==0)next
 }
 tab=tryCatch(load_input(g),error=function(e){cat('READ_ERROR',g,conditionMessage(e),'\n');NULL})
 if(!is.null(tab))for(i in 1:nrow(current))tryCatch(model(g,current[i],tab),error=function(e)cat("FIT_ERROR",current$contrast[i],conditionMessage(e),"\n"))
 rm(tab);gc()
}
