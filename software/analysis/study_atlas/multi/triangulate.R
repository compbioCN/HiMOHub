suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
root=Sys.getenv("HIMOHUB_DISCOVERY_COHORT","../../discovery_cohort")
e=fread('evidence.tsv.gz',colClasses=list(character=c("disease_id","gene","feature")))
stopifnot(nrow(e)==543752,all(e$fdr>=0&e$fdr<=1),!anyDuplicated(e[,.(modality,disease_id,contrast,feature)]))
q=e[modality=="CpG_RNA",.(gene,feature,partial_r=effect,cor_fdr=fdr)]
d=e[modality=='DNA_methylation',.(gene,feature,disease_id,methyl_effect=effect,methyl_fdr=fdr)]
res=list()
for (id in c('08.01','08.02')){
 gene_stats=fread(file.path(root,'results','PD_RNA',if(id=="08.01")'case_control.tsv.gz' else 'gingivitis_control.tsv.gz'))
 gene_stats=gene_stats[symbol!=""&!is.na(symbol),.(gene=symbol,rna_effect=effect,rna_fdr=fdr)]
 z=merge(merge(q,d[disease_id==id],by=c('gene','feature')),gene_stats,by='gene')
 stopifnot(nrow(z)==nrow(q))
 z[,three_bh_hits:=as.integer(methyl_fdr<.05&rna_fdr<.05&cor_fdr<.05)]
 print(z[three_bh_hits==1,.(n=.N,genes=uniqueN(gene))])
 res[[id]]=z
}
fwrite(rbindlist(res),'gingival_joint.tsv.gz',sep='\t',na='')
s=fread('spatial_sums.tsv.gz')
p=fread('spatial_profiles.tsv',colClasses='character')
raw=as.matrix(s[,-1]);stopifnot(identical(colnames(raw),p$profile))
outs=list()
for (id in c('06.01','06.02')){
 a=which(p$disease_id==id&p$tissue_status=='lesion')
 b=which(p$disease_id==id&p$tissue_status=='reference')
 stopifnot(identical(p$subject[a],p$subject[b]))
 d=log2(edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(raw[,c(a,b)])))+1)
 delta=d[,seq_along(a)]-d[,seq_along(a)+length(a)]
 z=e[modality=='spatial_RNA'&disease_id==id,.(gene,disease_id,effect,fdr)]
 delta=delta[match(z$gene,s$gene),]
 z[,':='(n_pairs=ncol(delta),n_same_direction=rowSums(delta*sign(effect)>0),min_change=apply(delta,1,min),max_change=apply(delta,1,max))]
 outs[[id]]=z
}
fwrite(rbindlist(outs),'spatial_direction.tsv.gz',sep='\t')
print(rbindlist(outs)[gene%in%c('SLC2A3','TMEM45A','SDF2L1')])
