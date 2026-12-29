suppressPackageStartupMessages({library(data.table);library(matrixStats);library(edgeR)})
setDTthreads(1)
tmp=Sys.getenv('S5');args=commandArgs(TRUE)
w=file.path(tmp,'expr');dir.create(w,showWarnings=FALSE)
rd=function(p)fread(p,sep='\t',colClasses='character',na.strings=NULL,quote='')
z=rd('source.tsv');m=rd(file.path(tmp,'units.tsv'))
q=rd(file.path(Sys.getenv('HIMO_DISCOVERY_COHORT'),'design/gene_reference.tsv'))
uq=function(x)!(duplicated(x)|duplicated(x,fromLast=TRUE))
ann=q[uq(Symbol)]
ens=q[uq(Symbol)&uq(EnsemblGeneID)&EnsemblGeneID!='']
ar=fread(cmd=paste('gzip -cd',shQuote(file.path(Sys.getenv('HIMO_STUDY_HARMONIZATION'),'bulk/array_map.tsv.gz'))),sep='\t',colClasses='character',na.strings=NULL,quote='')[!is.na(symbol)&symbol!='']
save0=function(d,p){
 x=as.matrix(d[,-1]);stopifnot(all(is.finite(x)),!anyDuplicated(colnames(x)))
 f=file.path(w,p);writeLines(colnames(x),paste0(f,'.genes'));writeLines(d$sample,paste0(f,'.samples'));writeBin(as.numeric(t(x)),paste0(f,'.f32'),size=4)
}
if(args[1]=='discovery_cohort'){
 for(k in rd(file.path(Sys.getenv('HIMO_DISCOVERY_COHORT'),'design/analyses.tsv'))$job){
  a=readRDS(file.path(Sys.getenv('HIMO_DISCOVERY_COHORT'),'results',k,'normalized.rds'))
  iv=which(uq(a$symbol)&!is.na(a$symbol)&a$symbol!='')
  x=a$expression[iv,,drop=F];rownames(x)=a$symbol[iv]
  stopifnot(identical(colnames(x),a$samples$sample_id))
  save0(data.table(sample=colnames(x),t(x)),k)
 }
 quit(save='no')
}
load=function(a){
 f=if(grepl('_derived',a$filename)) file.path(tmp,'replay','task','work',paste0(sub('GEO/GSE','',a$project),'.gz'))else file.path(tmp,'sources',a$file_id)
 gid=sub("GEO/GSE","",a$project);if(gid%in%c("351251","121212","199152"))f=file.path(tmp,paste0(gid,".tsv.gz"))
 sep=if(grepl('[.]csv',a$filename))',' else '\t'
 con=gzfile(f,'rt');on.exit(close(con));lines=readLines(con,warn=F)
 if(a$project=='GEO/GSE102628'){h=grep('^GeneID',lines);stopifnot(length(h)==2);lines=lines[-h[2]]}
 if(a$assay=='array'){u=grep('^!series_matrix_table_begin',lines);v=grep('^!series_matrix_table_end',lines);stopifnot(length(u)==1,length(v)==1);lines=lines[(u+1):(v-1)]}
 h=strsplit(lines[1],sep,fixed=T)[[1]]
 if(length(h)+1==length(strsplit(lines[2],sep,fixed=T)[[1]]))h=c('id',h)
 lines[1]=paste(c('id',paste0('s',seq_len(length(h)-1))),collapse=sep)
 t=fread(text=lines,sep=sep,colClasses=list(character=1),header=T,na.strings=c('null','NA','NaN',''),strip.white=F,showProgress=F)
 stopifnot(length(h)==ncol(t))
 t
}
model=function(r,d){
 s=m[idx==r$idx];j=as.integer(s$col)
 x=as.matrix(d[,..j]);rownames(x)=d[[1]];colnames(x)=s$sample
 g=sub('GEO/GSE','',r$project)
 if(g%in%c('154200','125916','208303')){
  keep=uq(rownames(x))
  if(g=='154200')keep=keep&!grepl('^[0-9]+-(Mar|Sep|Dec|Oct|Jan|Feb|Apr|May|Jun|Jul|Aug|Nov)$',rownames(x))
  x=x[keep,,drop=F]
 }
 stopifnot(is.numeric(x),!anyDuplicated(rownames(x)),!anyDuplicated(s$sample))
 x=x[rowSums(!is.finite(x))==0,,drop=F];ids=rownames(x)
 if(r$assay=='array'){
  mp=ar[platform==r$platform];stopifnot(!anyDuplicated(mp$feature),nrow(mp)>10)
  sy=mp$symbol[match(ids,mp$feature)];j=which(!is.na(sy));x=x[j,,drop=FALSE]
  if(r$transform=='log2(x+1)')x=log2(x+1)
  if(r$transform=='asinh_log2')x=asinh(x)/log(2)
  grp=split(seq_along(j),sy[j])
  exp=t(vapply(grp,function(l)colMedians(x[l,,drop=F]),numeric(ncol(x))))
  rownames(exp)=names(grp)
  exp=exp[rowVars(exp)>1e-12,,drop=FALSE]
 }else{
  if(mean(grepl('^[0-9]+$',ids))<.5&&mean(startsWith(ids,'ENSG'))<.5){sy=ids;sy[!sy%in%ann$Symbol]=NA_character_}
  else if(mean(startsWith(ids,'ENSG'))>=.5)sy=ens$Symbol[match(sub('[.][0-9]+$','',ids),ens$EnsemblGeneID)]
  else sy=ann$Symbol[match(ids,ann$GeneID)]
  sy[!uq(sy)]=NA_character_
  if(r$assay=='normalized'){
   k=rowSums(x>=1)>=min(table(s$arm)) & rowVars(x)>1e-10
   exp=log2(x[k,,drop=F]+1)
  }else{
   y=DGEList(counts=x);k=filterByExpr(y,group=s$arm);y=calcNormFactors(y[k,,keep.lib.sizes=F]);exp=cpm(y,log=T,prior.count=2)
  }
  i=which(!is.na(sy[k])&sy[k]!='');exp=exp[i,,drop=F];rownames(exp)=sy[k][i]
 }
 stopifnot(nrow(exp)>10,all(is.finite(exp)))
 save0(data.table(sample=s$sample,t(exp)),r$idx)
}
ids=unique(z$file_id);k=as.integer(args[1]);L=as.integer(args[2])
for(fid in ids[(seq_along(ids)-1)%%L==k]){
 s=z[file_id==fid];s=s[!file.exists(file.path(w,paste0(s$idx,'.f32')))]
 if(!nrow(s))next
 tryCatch({d=load(s[1]);for(i in seq_len(nrow(s)))model(s[i],d);rm(d);print(c(s$project[1],nrow(s)))},error=function(e)cat('HOLD',s$project[1],e$message,'\n'))
}
