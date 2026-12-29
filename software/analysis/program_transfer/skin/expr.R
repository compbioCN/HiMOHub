suppressPackageStartupMessages({library(data.table);library(matrixStats);library(edgeR)})
setDTthreads(1)
dk=Sys.getenv("DK")
readtab=function(p)fread(p,sep='\t',quote='',colClasses='character',na.strings=NULL)
inputs=readtab('inputs.tsv')
g=readtab('../../discovery_cohort/design/gene_reference.tsv')
uq=function(x)!(duplicated(x)|duplicated(x,fromLast=T))
ga=g[uq(Symbol)]
ens=g[uq(Symbol)&uq(EnsemblGeneID)&EnsemblGeneID!='']
mp=fread(cmd='gzip -cd ../../study_harmonization/bulk/array_map.tsv.gz',sep='\t',colClasses='character',na.strings=NULL,quote='')
getexpr=function(k){
 if(startsWith(k,"PSO")){
  ss=readtab('samples.tsv')[source==k]
  xx=fread(file.path(dk,paste0(k,'.txt')),sep='\t',skip=1,header=FALSE,showProgress=FALSE)
  setnames(xx,c('id',strsplit(readLines(file.path(dk,paste0(k,'.txt')),n=1),'\t')[[1]]))
  stopifnot(all(ss$column %in% names(xx)))
  y=ens$Symbol[match(xx[[1]],ens$EnsemblGeneID)]
  idx=which(!is.na(y)&uq(y))
  x=as.matrix(xx[idx,ss$column,with=FALSE]);rownames(x)=y[idx]
  return(x)
 }
 r=inputs[gse==k]
 f=gzfile(file.path(dk,paste0(k,'.gz')),'rt');l=readLines(f,warn=FALSE);close(f)
 if(r$assay=='array'){
  a=grep('^!series_matrix_table_begin',l);b=grep('^!series_matrix_table_end',l)
  stopifnot(length(a)==1,length(b)==1)
  l=l[(a+1):(b-1)]
 }
 sep=if(k=='268958')' ' else '\t'
 if(k=="268958")l[1]=paste("gene",l[1])
 d=fread(text=l,header=TRUE,sep=sep,showProgress=F,colClasses=list(character=1),na.strings=c('null','NA','NaN',''),strip.white=TRUE)
 h=gsub('"','',colnames(d)[-1]);stopifnot(!anyDuplicated(h))
 x=as.matrix(d[,-1,with=FALSE]);colnames(x)=h;s=d[[1]];ix=which(uq(s)&!is.na(s)&s!=''&rowSums(!is.finite(x))==0)
 x=x[ix,,drop=F];s=s[ix]
 if(r$assay=='array'){
  q=mp[platform==r$platform];stopifnot(!anyDuplicated(q$feature))
  sym=q$symbol[match(s,q$feature)];a=which(!is.na(sym));sp=split(a,sym[a]);idx=vapply(sp,function(v)v[1],1L)
  xx=x[idx,,drop=F];rownames(xx)=names(sp)
  for(i in which(lengths(sp)>1))xx[i,]=colMedians(x[sp[[i]],,drop=F])
  return(xx)
 }
 if(k=='268958')sy=ens$Symbol[match(s,ens$EnsemblGeneID)] else sy=ga$Symbol[match(s,ga$Symbol)]
 j=which(!is.na(sy)&uq(sy));stopifnot(all(x>=0))
 xx=edgeR::cpm(x[j,,drop=F],log=FALSE);rownames(xx)=sy[j]
 xx
}
info=list()
for(k in c(inputs$gse,'PSO_tx_skin','PSO_tx_blood','PSO_tx_repeat')){
 a=getexpr(k)
 stopifnot(!anyDuplicated(rownames(a)),!anyDuplicated(colnames(a)),nrow(a)>7000,all(is.finite(a)))
 info[[k]]=data.frame(source=k,nrow=nrow(a),ncol=ncol(a),median=median(a),q95=as.numeric(quantile(a,.95)),min=min(a),first=colnames(a)[1])
 print(info[[k]])
 saveRDS(a,file.path(dk,paste0(k,'.rds')),compress=FALSE)
}
fwrite(rbindlist(info),'matrices.tsv',sep='\t')
