suppressPackageStartupMessages({library(EnsDb.Hsapiens.v86);library(rtracklayer);library(data.table)})
options(warn=1);setDTthreads(1)
g=as.data.table(as.data.frame(genes(EnsDb.Hsapiens.v86,columns=c("gene_name","gene_biotype"))))
g=g[seqnames%in%c(as.character(1:22),'X','Y') & gene_biotype=='protein_coding']
g[,tss:=ifelse(strand=='+',start,end)-1L]
setorder(g,gene_name,gene_id);g=g[!duplicated(gene_name)]
fwrite(g[,.(chr=paste0('chr',seqnames),tss,symbol=gene_name,gene_id)],'tables/reference38.tsv',sep='\t')
t=fread("tracks.tsv",quote="")
for(p in unique(t$project)){
 x=t[project==p];s=seqlengths(BigWigFile(x$path[1]));print(list(p,s[seq_len(3)]))
}
