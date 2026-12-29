suppressPackageStartupMessages({library(data.table);library(matrixStats)})
setDTthreads(1)
plan=fread('plan.tsv',colClasses='character',na.strings=NULL)
mm=fread('members.tsv',colClasses='character',na.strings=NULL)
targets=fread('work/target.tsv')$gene
ar=fread(cmd='gzip -cd ../../HiMOHub_phase3_final/bulk/array_map.tsv.gz',colClasses='character',na.strings=NULL)
masks=lapply(setNames(plan$model,plan$model),function(k)fread(paste0('work/',k,'.map.tsv'),colClasses='character',na.strings=NULL))
matched8=paste0('A',18:25)
plan=plan[model%in%matched8]
runs=unique(plan$fn)
for(id in seq_along(runs)){
 ff=runs[id];subp=plan[fn==ff]
 src0=subp$src[1]
 if(Sys.getenv('EXTRA','')=='yes'&&!any(subp$model%in%c('B52','A939')))next
 if(src0=='rds'){
  o=readRDS(ff)
  raw=o$expression
  rownames(raw)=o$feature
  colnames(raw)=o$samples$sample_id
 }else if(src0!='sc'){
  con=gzfile(ff,'rt')
  ll=readLines(con,warn=FALSE)
  close(con)
  arr=startsWith(src0,'GPL')
  if(arr)ll=ll[(grep('^!series_matrix_table_begin',ll)+1):(grep('^!series_matrix_table_end',ll)-1)]
  if(length(strsplit(ll[1],'\t')[[1]])+1==length(strsplit(ll[2],'\t')[[1]]))ll[1]=paste0('gene\t',ll[1])
  t=fread(text=ll,sep='\t',header=TRUE,colClasses=list(character=1),na.strings=c('null','NA','NaN',''))
  raw=as.matrix(t[,-1]);rownames(raw)=t[[1]]
  rm(t,ll)
  if(arr){
   if(any(subp$model%in%c('B52','A939')))raw=raw[rowSums(!is.finite(raw[,as.integer(mm[model%in%subp$model]$col)-1L,drop=FALSE]))==0,,drop=FALSE]
   ix=match(rownames(raw),ar[platform==src0]$feature)
   sy=ar[platform==src0]$symbol[ix]
   if(subp$transform[1]=='log2(x+1)')raw=log2(raw+1)
   sp=split(which(!is.na(sy)),sy[!is.na(sy)])
   z=raw[vapply(sp,function(i)i[1],1L),,drop=FALSE]
   rownames(z)=names(sp)
   for(j in which(lengths(sp)>1))z[j,]=colMedians(raw[sp[[j]],,drop=FALSE])
   raw=z;rm(z)
  }
 }
 for(k in subp$model){
  cat('Reading',k,'\n')
  tryCatch({
   if(src0=='sc'){
    f=fread(cmd=paste('gzip -cd',file.path(ff,'features.tsv.gz')),colClasses='character')
    raw=matrix(readBin(paste0('work/',k,'.bin'),'integer',n=100000000,size=4,endian='little'),nrow(f))
    rownames(raw)=f$ensembl
   }
   matched=matched8
   if(k%in%c('A488','A489'))matched=c('A488','A489')
   if(!k%in%c('A488','A489') && src0=='sc')matched=k
   common=Reduce(intersect,lapply(masks[matched],function(u)u$gene))
   map=masks[[k]][gene%in%common]
   ix=match(map$feature,rownames(raw));cat('missing',sum(is.na(ix)),'\n')
   stopifnot(!anyNA(ix),!anyDuplicated(map$gene))
   ss=mm[model==k];cols=as.integer(ss$col)
   if(src0!='sc'&&src0!='rds')cols=cols-1L
   if(src0=='rds'||startsWith(src0,'GPL'))stopifnot(all(colnames(raw)[cols]==ss$sid))
   x=raw[ix,cols,drop=FALSE]
   stopifnot(all(is.finite(x)))
   hit=which(map$gene%in%targets)
   ranks=apply(x,2,function(v)(rank(v)[hit]-.5)/length(v)*100)
   q=data.table(gene=map$gene[hit],ranks);setnames(q,c('gene',ss$sid))
   fwrite(q,paste0('work/',k,'.joint.tsv'),sep='\t',quote=FALSE)
   cat('SUCCESS',k,nrow(x),length(hit),'\n')
  },error=function(e)cat('ERROR',k,conditionMessage(e),'\n'))
 }
 rm(raw);gc()
}
