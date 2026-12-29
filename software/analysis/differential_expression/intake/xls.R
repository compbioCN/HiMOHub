library(readxl)
f=read.delim('files.tsv',quote='',stringsAsFactors=FALSE)
f=f[f$category=='result' & f$ext=='xls',]
for(i in seq_len(nrow(f))){
 try({
 row=f[i,];s=row$path
 if(grepl('.gz$',s)){
  tmp=tempfile(fileext='.xls');a=gzfile(s,'rb');bytes=readBin(a,what='raw',n=180000000);close(a)
  if(bytes[1]!=as.raw(208))next
  writeBin(bytes,tmp);s=tmp
 }
 a=read_xls(s,col_names=FALSE,.name_repair='minimal')
 print(c(row$idx,dim(a),paste(head(a[1,],8),collapse=' ')))
 write.table(a,paste0('out/r',row$idx,'_',substr(row$file_id,1,8),'.tsv'),sep='\t',quote=TRUE,row.names=FALSE,col.names=FALSE,na='')
 },silent=TRUE)
}
