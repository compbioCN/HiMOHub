library(uwot)
library(data.table)
x=fread(cmd='gzip -dc states/coordinates.tsv.gz')
set.seed(7318)
l=c("T","MonoMac","Epithelial","B","NK","Fibroblast","DC","Endothelial","Mural","Neuron","Astrocyte","Oligodendrocyte","OPC","Microglia","Mast","Plasma")
map=rbindlist(lapply(intersect(l,unique(x$lineage)),function(key){
  z=x[lineage==key]
  y=umap(as.matrix(z[,paste0('p',0:19),with=FALSE]),n_threads=3,n_sgd_threads=1,n_neighbors=25,min_dist=.28,metric='cosine',n_epochs=180)
  message(key,' ',nrow(z))
  z[,.(contrast,source_row,lineage,state,arm,author,U1=y[,1],U2=y[,2])]
}))
fwrite(map,'states/umap.tsv.gz',sep='\t')
