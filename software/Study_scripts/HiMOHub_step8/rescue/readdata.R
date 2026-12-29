suppressMessages(library(Matrix))
options(warn=-1)
for(k in commandArgs(TRUE)){
 message("start ",k)
 tryCatch({
 b=paste0('.cache/',k)
 if(file.exists(paste0(b,'.p'))) next
 con=gzfile(b,'rb')
 h=readBin(con,"raw",2);close(con)
 if(all(h==as.raw(c(31,139)))){con=pipe(paste('gzip -dc',shQuote(b)),'rb');x=readRDS(gzcon(con));close(con)}else{x=readRDS(b)}
 print(list(k=k,cls=class(x),n=dim(x)))
 if(inherits(x,'Seurat')){
  print(names(x@assays));a=x@assays[['RNA']]
  if(inherits(a,'Assay5')){
   print(names(a@layers));mat=a@layers[['counts']]
   if(!is.null(mat))dimnames(mat)=list(rownames(a@features),rownames(a@cells))
  }else mat=a@counts
  m=x@meta.data;print(names(m))
  if(!is.null(mat)&&identical(colnames(mat),rownames(m))){
   mm=m[,sapply(m,is.atomic),drop=FALSE];write.table(mm,paste0(b,'.md'),sep='\t',row.names=FALSE,quote=FALSE)
  }
 }else if(inherits(x,'dgCMatrix')||is.matrix(x))mat=x else{print(head(names(x)));next}
 if(!inherits(mat,'dgCMatrix'))mat=as(mat,'dgCMatrix')
 print(dim(mat));print(head(rownames(mat)))
 stopifnot(nrow(mat)>=1000,ncol(mat)>=30,!is.null(rownames(mat)),all(mat@x>=0),all(mat@x==floor(mat@x)))
 writeLines(rownames(mat),paste0(b,'.gene'));if(!is.null(colnames(mat)))writeLines(colnames(mat),paste0(b,'.bc'))
 writeBin(mat@i,paste0(b,'.i'));writeBin(as.integer(mat@x),paste0(b,'.x'));writeBin(mat@p,paste0(b,'.p'))
 },error=function(e)message('FAIL ',k,' ',conditionMessage(e)))
 if(exists("x"))rm(x);if(exists("mat"))rm(mat);if(exists("a"))rm(a);gc()
}
