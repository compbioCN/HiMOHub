# Load frozen analysis methods without reading or writing the original analysis files.
Sys.setenv(LOAD_ONLY='1')
source('../bulk/scripts/models.R')
tab=fread(cmd='gzip -cd work/counts.tsv.gz',header=TRUE,sep='\t',check.names=FALSE)
stopifnot(nrow(tab)==58302L, ncol(tab)==57L)
for(i in seq_len(nrow(plan))){
 z=plan[i]
 ss=meta[contrast==z$contrast]
 stopifnot(all(ss$sample_id==names(tab)[as.integer(ss$col)]))
 model("pmcnmo",z,tab)
}
tag="PMC7275086__AQP4"
qc=fread('work/PMC7275086__AQP4.qc.tsv')
out=qc[outlier==1L]$sample_id
if(length(out)>0L){
 k=paste0(tag,"_without_qc_flags")
 ss=meta[contrast==tag & !sample_id %in% out]
 stopifnot(min(table(ss$arm))>=8, nrow(ss)+length(out)==44)
 ss[,contrast:=k]
 meta=rbind(meta,ss)
 z=copy(plan[contrast==tag])
 z[,':='(contrast=k,n1=as.character(sum(ss$arm=='case')),n0=as.character(sum(ss$arm=='control')),role='sensitivity',notes='Removed initial marginal QC outliers as a sensitivity analysis only.')]
 model("pmcnmo",z,tab)
}
fwrite(meta,'nmo_model_samples.tsv',sep='\t',quote=FALSE)
