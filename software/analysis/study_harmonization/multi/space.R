suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma)})
setDTthreads(1)
rd=function(f)fread(f,sep='\t',quote='',na.strings=NULL,colClasses='character',data.table=FALSE)
work=Sys.getenv('B2WORK')
wr=function(d,p)fwrite(d,file.path(work,p),sep='\t',quote=FALSE,na='')
s=rd('sources.tsv')
colnames(s)[which(colnames(s)=='filename')]='fn'
ev=list();design=list();pairdir=list()
run=function(tag,source,dx,dname,site,X,counts,genes,symbols,description,grade0){
 stopifnot(nrow(counts)==length(genes),!anyDuplicated(genes),ncol(counts)==nrow(X),qr(X)$rank==ncol(X),all(is.finite(counts)),all(counts>=0))
 pair=startsWith(tag,'SS_')
 g=X[,'case']
 y=DGEList(counts=counts)
 keep=filterByExpr(y,group=g)
 y=calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method='TMM')
 z=voom(y,X,plot=FALSE)
 mod=eBayes(lmFit(z,X),robust=TRUE)
 b=mod$coefficients[,'case'];se=mod$stdev.unscaled[,'case']*sqrt(mod$s2.post)
 ci=qt(.975,mod$df.total)*se
 p=mod$p.value[,'case'];q=p.adjust(p,'BH')
 stopifnot(all(is.finite(c(p,b,se,ci))))
 src=s[s$fn==source,];stopifnot(nrow(src)==1)
 n1=sum(g);n0=if(pair)0 else sum(1-g)
 ev[[tag]]<<-data.table(gene=symbols[keep],feature=genes[keep],modality='spatial_RNA',project=src$project,disease_id=dx,disease=dname,tissue=site,contrast=tag,unit=if(pair)'subject_pair'else 'specimen',n1,n0,effect=b,se,lo=b-ci,hi=b+ci,p,fdr=q,scale='log2FC',grade=grade0,file_id=src$file_id)
 design[[tag]]<<-data.table(contrast=tag,project=src$project,disease_id=dx,n1,n0,n_coef=ncol(X),residual_df=nrow(X)-ncol(X),max_leverage=max(rowSums(qr.Q(qr(X))^2)),description,source_key=source,n_input=length(genes),n_test=sum(keep))
 wr(as.data.table(X),paste0(tag,'_X.tsv'))
 wr(as.data.table(z$E),paste0(tag,'_Y.tsv'))
 wr(as.data.table(z$weights),paste0(tag,'_W.tsv'))
 if(pair){
  a=z$E[,g==1]-z$E[,g==0]
  wr(data.table(feature=genes[keep],gene=symbols[keep],pairs=ncol(a),n_positive=rowSums(a>0),n_negative=rowSums(a<0),median_logCPM_difference=apply(a,1,median)),'gland_direction.tsv')
 }
 cat(tag,n1,n0,sum(keep),sum(q<.05),'\n')
}
d=rd('gland_profiles.tsv')
a=fread('gland_counts.tsv.gz',sep='\t',quote='',check.names=FALSE,na.strings=NULL,colClasses=list(character=c(1,2)),data.table=FALSE)
ys=as.matrix(a[,-(1:2)])
stopifnot(identical(colnames(ys),d$id),all(table(d$donor,d$area)==1),all(colSums(ys)==as.numeric(d$umi)),identical(d$donor[d$area=='high'],d$donor[d$area=='low']))
X=model.matrix(~case+donor,transform(d,case=1*(area=='high')))
src=rd('gland_donors.tsv')
primary=s$fn[match(src$file_id[1],s$file_id)]
run('SS_visium_immune_high_vs_low',primary,'01.04','干燥综合征','labial gland',X,ys,a$feature,a$gene,
    'Within each Sjogren donor, upper vs lower quartile of relative immune score. Pooled across 11 files. See gland_donors.tsv for all accessions. Score and RNA are derived from the same data.','inferred_spot_context')
d=rd('cosmx_profiles.tsv')
z=fread('cosmx_counts.tsv.gz',sep='\t',quote='',check.names=FALSE,na.strings=NULL,colClasses=list(character=1),data.table=FALSE)
yy=as.matrix(z[,-1,drop=FALSE]);stopifnot(identical(colnames(yy),paste0(d$gsm,'_',d$lineage)),all(colSums(yy)==as.numeric(d$library)))
ref=rd(file.path(Sys.getenv('HIMOHUB_DISCOVERY_COHORT','../../discovery_cohort'),'design/gene_reference.tsv'))
sym=ifelse(z$feature%in%ref$Symbol,z$feature,'')
for(group in c('CD','UC'))for(lin in sort(unique(d$lineage))){
 j=d$lineage==lin & d$diagnosis%in%c(group,'HC')
 stopifnot(sum(j)==6,!anyDuplicated(d$gsm[j]))
 X=model.matrix(~case,data.frame(case=1*(d$diagnosis[j]==group)))
 run(paste0('GSE234713_',group,'_vs_HC_',lin),'GSE234713_CosMx_annotation.csv.gz',if(group=='CD')'02.01'else '02.02',if(group=='CD')'克罗恩病'else '溃疡性结肠炎','colon',X,yy[,j],z$feature,sym,
    paste0('CosMx colon ',lin,' in ',group,' vs non-IBD. Three specimens per group, shared controls, targeted panel. SingleR2-derived labels.'),'small_spatial_cell_class')
}
wr(rbindlist(ev),'sp_evidence.tsv.gz')
wr(rbindlist(design),'sp_contrasts.tsv')
