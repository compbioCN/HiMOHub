suppressPackageStartupMessages(library(data.table));setDTthreads(1)
get1=function(p)readRDS(Sys.glob(file.path(Sys.getenv('EXTCACHE'),'*',p)))
x=as.matrix(get1('1.16S.ASV*.rds'));s=as.data.frame(get1('1.sample*.rds'));t=get1('1.taxonomy*.rds')
stopifnot(!anyDuplicated(s$SampleID),!anyDuplicated(colnames(x)),setequal(colnames(x),s$SampleID),!anyDuplicated(rownames(x)),all(rownames(x)%in%rownames(t)),min(x)>=0,all(is.finite(x)))
s=s[match(colnames(x),s$SampleID),];t=t[rownames(x),]
tax=sub('^.*;g__([^;]*).*','\\1',t$Taxon)
ok=grepl(';g__',t$Taxon)&startsWith(t$Taxon,'k__Bacteria;') & !grepl('uncultured|unclassified|^$|metagenome|unknown|^gut |ambiguous|^NA$',tax,ignore.case=TRUE)&!is.na(t$Confidence)&t$Confidence>=.8
ok[is.na(ok)]=FALSE
y=rowsum(x[ok,],tax[ok],reorder=TRUE)
meta=data.frame(sample=s$SampleID,group=s[[4]],region=s[[5]],month=s[[1]],depth=colSums(x),assigned=colSums(y),asv=colSums(x>0))
fwrite(meta,'tables/gsa_samples.tsv',sep='\t')
fwrite(data.frame(asv=rownames(x),genus=ifelse(ok,tax,''),taxonomy=t$Taxon,confidence=t$Confidence),'tables/gsa_taxonomy.tsv.gz',sep='\t')
fwrite(as.data.frame(y),'tables/gsa_genus.tsv.gz',row.names=TRUE,sep='\t')
print(dim(y));print(table(meta$month,meta$group));print(summary(meta$depth));print(sum(duplicated(as.data.frame(t(y)))))
