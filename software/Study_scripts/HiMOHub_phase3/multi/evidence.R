suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
sources=fread('sources.tsv')
ds=c('08.01'='牙周炎','08.02'='牙龈炎','06.01'='银屑病','06.02'='特应性皮炎','01.01'='类风湿关节炎','08.01|08.02'='牙周炎及牙龈炎')
tab=function(name) fread(paste0('work/',name,'_results.tsv.gz'),colClasses=list(character=c('gene','feature','contrast')))
m=tab('methyl');pr=tab('protein');sp=tab('space');cr=tab('association')
tables=list()
add=function(key,x,mod,dx,site,label,u,a,b,scale0,grade0){
 src=sources[code==key]
 stopifnot(nrow(src)==1,all(x$lo<=x$effect),all(x$effect<=x$hi),max(abs(p.adjust(x$p,'BH')-x$fdr))<1e-10,!anyDuplicated(x$feature))
 set(x,j='contrast',value=label)
 x[,':='(modality=mod,project=src$project,disease_id=dx,disease=unname(ds[dx]),tissue=site,unit=u,n1=a,n0=b,scale=scale0,grade=grade0,file_id=src$file_id)]
 tables[[paste(mod,dx)]]<<-x
}
add('methyl',m[contrast=='case'],'DNA_methylation','08.01','gingiva','periodontitis_vs_health','specimen',12L,12L,'source_methylation_units','TSS_proximity')
add('methyl',m[contrast=='gingivitis'],'DNA_methylation','08.02','gingiva','gingivitis_vs_health','specimen',12L,12L,'source_methylation_units','TSS_proximity')
add('methyl',cr,'CpG_RNA','08.01|08.02','gingiva','partial_corr_across_three_groups','paired_specimen',36L,0L,'partial_Pearson_r','matched_assays')
add('protein',pr,'Olink','01.01','plasma','early_RA_vs_controls','subject',11L,63L,'normalized_NPX','antibody_assay')
for (dx in c('06.01','06.02'))add('space',sp[contrast==dx],'spatial_RNA',dx,'skin','lesion_vs_nonlesion','subject_pair',if(dx=='06.01')3L else 4L,0L,'log2FC','small_paired_exploratory')
e=rbindlist(tables)
setcolorder(e,strsplit('gene feature modality project disease_id disease tissue contrast unit n1 n0 effect se lo hi p fdr scale grade file_id',' ')[[1]])
z=e[,.(n_tests=.N,n_BH05=sum(fdr<.05),n_genes=uniqueN(gene[gene!=''])),by=.(modality,disease_id,contrast,n1,n0)]
print(z)
fwrite(z,'summary.tsv',sep='\t')
fwrite(e,'evidence.tmp',compress='gzip',compressLevel=3,sep='\t',na='')
stopifnot(file.rename('evidence.tmp','evidence.tsv.gz'))
