suppressPackageStartupMessages(library(Matrix))
d=Sys.getenv('GEOCACHE')
name=commandArgs(TRUE)[1]
x=readRDS(file.path(d,paste0(name,'.rds')))
m=attr(x,'meta.data')
a=attr(x,'assays')
f=function(s)file.path(d,paste0(name,'.',s))
vars=if(name=="skin")names(m)[!grepl("snn|score|ratio|weight|diff|cxds",names(m))] else names(m)
write.table(m[,vars],f("meta"),sep="\t",quote=FALSE,row.names=FALSE)
for(k in intersect(c("RNA","ADT"),names(a))){
 z=attr(a[[k]],'counts')
 stopifnot(inherits(z,'dgCMatrix'),identical(colnames(z),rownames(m)),all(is.finite(z@x)),min(z@x)>=0,max(z@x)<2^31,all(z@x==trunc(z@x)))
 for(field in c("x","p","i"))writeBin(as.integer(attr(z,field)),f(paste0(k,field)),endian="little")
 writeLines(rownames(z),f(paste0(k,"genes")))
 print(dim(z));if(k=='RNA')print(summary(colSums(z)-m$nCount_RNA))
}
