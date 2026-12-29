suppressPackageStartupMessages({library(data.table);library(edgeR); library(limma)})
setDTthreads(1)
rd=function(s) fread(s,sep='\t',quote='',na.strings=NULL,colClasses='character',data.table=FALSE)
wr=function(x,n) fwrite(x,n,sep='\t',quote=FALSE,na='')
dx=rd('diseases.tsv')
ref=rd(file.path(Sys.getenv('HIMOHUB_DISCOVERY_COHORT','../../discovery_cohort'),'design/gene_reference.tsv'))
syms=function(x){
 out=ref$Symbol[match(x,ref$Symbol)]
 k=is.na(out)
 out[k]=ref$Symbol[match(sub('\\.[0-9]+$','',x[k]),ref$EnsemblGeneID)]
 out[is.na(out)]=''
 out
}
ev=list();sens=list();design=list();units=list();checks=list()
fit=function(tag,case,ctrl,code,tissue,unit,grade,min_n=1,min_count=1000,adjust=FALSE,kind='count',bcheck=FALSE){
 if(!file.exists(paste0('profiles_',tag,'.tsv')))return()
 d=rd(paste0('profiles_',tag,'.tsv'))
 a=fread(paste0('counts_',tag,'.tsv.gz'),sep='\t',quote='',na.strings=NULL,colClasses=list(character=1),data.table=FALSE)
 y=as.matrix(a[,-1]);gene=syms(a$feature)
 stopifnot(!anyDuplicated(a$feature),identical(colnames(y),d$id),all(is.finite(y)),isTRUE(all.equal(unname(colSums(y)),as.numeric(d$library))))
 if(kind=='count')stopifnot(all(y>=0 & y==round(y)))
 for(zone in sort(unique(d$region)))for(check in if(bcheck)c(FALSE,TRUE)else FALSE){
  i=d$group%in%c(case,ctrl) & d$region==zone & as.numeric(d$n)>=min_n & as.numeric(d$library)>=min_count
  if(check)i=i& d$batch=='0'
  h=d[i,];g=1L*(h$group==case);n1=sum(g);n0=sum(1-g)
  if(min(n1,n0)<3)next
  stopifnot(!anyDuplicated(h$unit))
  X=if(adjust)model.matrix(~g+batch,h)else model.matrix(~g)
  stopifnot(qr(X)$rank==ncol(X))
  m=y[,i,drop=FALSE]
  if(kind=='count'){
   k=filterByExpr(m,group=g);if(sum(k)<10)next
   obj=calcNormFactors(DGEList(counts=m[k,,drop=FALSE]),method='TMM')
   z=voom(obj,X,plot=FALSE)
  }else{
   k=apply(m,1,sd)>1e-8;if(sum(k)<10)next
   z=list(E=m[k,,drop=FALSE],weights=matrix(1,sum(k),ncol(m)))
  }
  fit=eBayes(lmFit(z$E,X,weights=z$weights),robust=TRUE,trend=kind!='count')
  b=fit$coefficients[,2];se=fit$stdev.unscaled[,2]*sqrt(fit$s2.post);ci=qt(.975,fit$df.total)*se
  p=fit$p.value[,2];q=p.adjust(p,'BH')
  stopifnot(all(is.finite(c(b,se,ci,p))),!anyNA(q))
  nm=gsub('[^A-Za-z_0-9]','_',paste(if(tag=='kidney')'GSE294965'else tag,case,'vs',ctrl,zone,sep='_'))
  err=max(sapply(unique(round(seq(1,length(b),length.out=15))),function(j)abs(lm.wfit(X,z$E[j,],z$weights[j,])$coefficients[2]-b[j])))
  stopifnot(err<1e-7)
  checks[[paste(nm,check)]]<<-data.table(contrast=nm,batch_zero=check,max_error=err)
  r=data.table(gene=gene[k],feature=a$feature[k],modality='spatial_RNA',project=h$project[1],disease_id=code,disease=dx$disease[match(code,dx$disease_id)],tissue=tissue,contrast=nm,unit=unit,n1,n0,effect=b,se,lo=b-ci,hi=b+ci,p,fdr=q,scale=if(kind=='count')'log2FC'else if(tag=='GSE273227')'normalized_difference'else 'log2_normalized_difference',grade=grade,file_id=h$file_id[1])
  if(check){sens[[nm]]<<-r;next}
  ev[[nm]]<<-r
  design[[nm]]<<-data.table(contrast=nm,project=h$project[1],disease_id=code,n1,n0,n_coef=ncol(X),residual_df=nrow(X)-ncol(X),max_leverage=max(rowSums(qr.Q(qr(X))^2)),description=paste(case,'vs',ctrl,zone,kind,if(adjust)'batch adjusted'else 'unadjusted'),source_key=tag,n_input=nrow(y),n_test=nrow(r))
  units[[nm]]<<-data.table(contrast=nm,h,case_indicator=g)
  cat(nm,n1,n0,sum(k),sum(q<.05),'\n')
 }
}
for(code in c('07.03','01.12','07.02'))fit('kidney',switch(code,'07.03'='GBM','01.12'='ANCA','07.02'='SLE'),'Cntrl',code,'kidney','patient_sample','targeted_spatial_panel',20,1000,FALSE,'count',TRUE)
fit('GSE310162','COPD','Normal','03.02','lung','specimen_cluster','inferred_repeated_title',20)
fit('GSE318039','COPD','healthy donor','03.02','lung','specimen','spatial_batch_adjusted',20,1000,TRUE)
fit('GSE252545','Active celiac disease','Control','02.09','duodenum','donor','small_spatial_study',20)
fit('GSE283625','Failure','Non_failure','02.02','colon','patient','small_pouch_outcome',20)
fit('GSE311745','IgAN','Normal','07.01','kidney','specimen_cluster','inferred_glomerulus_id')
if(file.exists('dsp.R'))source('dsp.R')
a=rbindlist(ev);wr(a,'rna.tsv.gz');wr(rbindlist(sens),'renal_batch0.tsv.gz');wr(rbindlist(units),'units.tsv');wr(rbindlist(design),'contrasts.tsv');wr(rbindlist(checks),'qa_lm.tsv')
