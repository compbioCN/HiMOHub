suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma)})
setDTthreads(1)
work=Sys.getenv('B2WORK')
inwork=function(f)file.path(work,paste0(f,'.tsv'))
rd=function(f)fread(f,sep='\t',na.strings=NULL,quote='',colClasses='character',data.table=FALSE,check.names=FALSE)
wr=function(d,p)fwrite(d,p,sep='\t',quote=FALSE,na='')
data=rd('sources.tsv')
Y=list();D=list();PR=list()
readmat=function(f){
 x=fread(f,sep='\t',quote='',na.strings='NA',data.table=FALSE,check.names=FALSE,colClasses=list(character=c(1,2)))
 y=as.matrix(x[,-c(1,2)])
 stopifnot(is.numeric(y),!anyDuplicated(x[[1]]),!anyDuplicated(colnames(y)))
 list(feature=x[[1]],gene=x[[2]],y=y)
}
one=function(label,source,m,dx,dname,site,scale0,grade0,profiles,meta,X,desc,paired=FALSE,specimen=FALSE){
 x=profiles$y[,meta$key,drop=FALSE]
 stopifnot(ncol(x)==nrow(X),identical(colnames(x),meta$key),nrow(X)-ncol(X)>=3,qr(X)$rank==ncol(X),!anyDuplicated(meta$key),identical(as.numeric(X[,'case']),as.numeric(meta$case)))
 if(paired)stopifnot(all(table(meta$subject,meta$case)==1)) else stopifnot(!anyDuplicated(meta$subject))
 keep=rowSums(!is.finite(x))==0
 if(m=='spatial_RNA' && paired){
  stopifnot(all(keep))
  d=DGEList(counts=x)
  keep=filterByExpr(d,group=meta$case)
  d=calcNormFactors(d[keep,,keep.lib.sizes=FALSE],method='TMM')
  x=voom(d,X,plot=FALSE)
 } else x=x[keep,,drop=FALSE]
 z=eBayes(lmFit(x,X),robust=TRUE)
 effect=z$coefficients[,'case'];se=z$stdev.unscaled[,'case']*sqrt(z$s2.post)
 half=qt(.975,z$df.total)*se;p=z$p.value[,'case'];q=p.adjust(p,'BH')
 stopifnot(all(is.finite(c(effect,p,q,half))),all(se>0))
 src=data[data$filename==source,];stopifnot(nrow(src)==1)
 n1=sum(meta$case==1);n0=if(paired)0L else sum(meta$case==0)
 out=data.table(gene=profiles$gene[keep],feature=profiles$feature[keep],modality=m,project=src$project,disease_id=dx,disease=dname,tissue=site,contrast=label,
 unit=if(paired)'subject_pair' else if(specimen)'specimen' else 'subject',n1,n0,effect,se,lo=effect-half,hi=effect+half,p,fdr=q,scale=scale0,grade=grade0,file_id=src$file_id)
 Y[[label]]<<-out
 D[[label]]<<-data.table(contrast=label,project=src$project,disease_id=dx,n1,n0,n_coef=ncol(X),residual_df=nrow(X)-ncol(X),max_leverage=max(rowSums(qr.Q(qr(X))^2)),description=desc,source_key=source)
 # Coefficient and source matrix for an independent least-squares check.
 wr(as.data.table(X),inwork(paste0(label,'_X')))
 wr(as.data.table(if(paired && m=='spatial_RNA')x$E else x),inwork(paste0(label,'_Y')))
 if(paired){
  if(m=='spatial_RNA')wr(as.data.table(x$weights),inwork(paste0(label,'_W')))
  est=if(m=='spatial_RNA')x$E else x
  a=split(seq_len(nrow(meta)),meta$subject)
  del=sapply(a,function(i)est[,i[meta$case[i]==1]]-est[,i[meta$case[i]==0]])
  PR[[label]]<<-data.table(contrast=label,feature=out$feature,gene=out$gene,pairs=ncol(del),n_positive=rowSums(del>0),n_negative=rowSums(del<0),median_delta=apply(del,1,median))
 }
 cat(label,n1,n0,nrow(out),sum(q<.05),'\n')
}
sk=readmat('skin_counts.tsv.gz')
s=rd('skin_pairs.tsv')
for(g in c('PsO','PsA')){
 a=transform(s[s$disease_group==g,],case=1*(arm=='Lesional'),subject=pair_id,key=gsm)
 X=model.matrix(~case+subject,a)
 one(paste0('GSE202011_',g,'_lesion_vs_nonlesion'),'GSE202011_series_matrix.txt.gz','spatial_RNA',if(g=='PsO')'06.01' else '01.09',
     if(g=='PsO')'银屑病' else '银屑病关节炎','skin','log2FC','small_paired_exploratory',sk,a,X,
     'Same-batch lesional vs nonlesional skin. One section per status and person. Sum over retained spots, TMM voom, paired limma.',TRUE)
}
a=transform(rd('lung_subjects.tsv'),case=1*(arm=='copd'),key=subject,oct=as.numeric(fraction_oct),aug=as.numeric(fraction_aug))
one('GSE237120_COPD_vs_smoker_controls','GSE237120_matrix_Log2_Q3_normalized.txt.gz','spatial_RNA','03.02','慢性阻塞性肺疾病','lung lymphoid follicle','mean_log2_Q3_difference','patient_ROI_mean',
    readmat(inwork('lung')),a,model.matrix(~case+oct+aug,a),'COPD vs smoker controls. Mean over regions per subject including multiple lobes, adjusted for OCT and August processing fractions.')
ib=readmat(inwork('GSE317366'));u=rd('ibd_specimens.tsv')
for(g in c('CD','UC')){
 a=transform(u[u$arm%in%c(g,'non-IBD'),],case=1*(arm==g),key=gsm)
 one(paste0('GSE317366_',g,'_vs_nonIBD'),'GSE317366_series_matrix.txt.gz','SomaScan',if(g=='CD')'02.01' else '02.02',
     if(g=='CD')'克罗恩病' else '溃疡性结肠炎','serum','log2_normalized_RFU','pediatric_aptamer',ib,a,model.matrix(~case,a),'Pediatric cases vs non-IBD, unadjusted. Shared non-IBD samples across CD and UC.')
}
sj=readmat(inwork('GSE197546'));u=rd(inwork('sjia'))
for(g in c('Active sJIA, no MAS','Inactive sJIA','sJIA-LD')){
 a=transform(u[u$arm%in%c(g,'Controls'),],case=1*(arm==g),key=gsm,age=as.numeric(age))
 stopifnot(min(table(a$center,a$case))>0)
 key=switch(g,'Active sJIA, no MAS'='active_sJIA_noMAS','Inactive sJIA'='inactive_sJIA','sJIA-LD'='sJIA_LD')
 one(paste0('GSE197546_',key,'_vs_controls'),'GSE197546_series_matrix.txt.gz','SomaScan','01.11','Still 病','serum','log2_normalized_RFU','pediatric_aptamer',sj,a,
     model.matrix(~case+age+sex+center,a),paste0(g,' vs controls. Nonhemolyzed, youngest eligible draw per phenotype, age, sex and site adjusted. Participants may recur across contrasts.'))
}
a=transform(rd(inwork('olink_specimens')),case=1*(arm=='progressor'),key=subject,age=as.numeric(age))
one('ALTRA_baseline_progressor_vs_nonprogressor','aifi_altra_sound-life_olink.csv','Olink','01.01','类风湿关节炎','plasma','normalized_NPX','at_risk_baseline',readmat(inwork('olink')),a,
    model.matrix(~case+age+sex+batch,a),'ACPA-positive at-risk participants only. Baseline levels by subsequent observed progression, age, sex and assay batch adjusted. No follow-up duration model.')
a=rd("saliva_lfq_specimens.tsv")
y=readmat(inwork('lfq'))
for(v in c('1','6')){
 b=transform(a[a$month%in%c('0',v),],case=1*(month==v))
 one(paste0('PXD043901_month',v,'_vs_baseline'),'proteinGroups.txt','MS_LFQ','08.01','牙周炎','saliva','log2_LFQ','paired_before_after',y,b,model.matrix(~case+subject,b),
     paste0('Month ',v,' after nonsurgical treatment vs baseline. Pairing inferred from LFQ column labels and study design. No untreated group. Complete positive human protein groups.'),TRUE)
}
a=rd("saliva_srm_specimens.tsv")
y=readmat(inwork('srm'))
for(g in c('Aggressive','Chronic','Gingivitis')){
 b=transform(a[a$arm%in%c('Healthy',g),],case=1*(arm==g),key=sample,subject=sample)
 one(paste0('PXD007535_',g,'_vs_healthy'),'1-s2.0-S1535947620322234-mmc1.zip','MS_SRM',if(g=='Gingivitis')'08.02' else '08.01',if(g=='Gingivitis')'牙龈炎' else '牙周炎',
  'saliva','source_SRM_units','specimen_level',y,b,model.matrix(~case,b),paste0('Published S14 ',g,' vs Healthy. Only reported specimens, shared controls, unadjusted.'),specimen=TRUE)
}
e=rbindlist(Y)
stopifnot(ncol(e)==20,uniqueN(e$contrast)==14,!anyDuplicated(e[,.(contrast,feature)]))
wr(e,'evidence.tsv.gz')
wr(rbindlist(D),'contrasts.tsv')
wr(rbindlist(PR),'paired_direction.tsv.gz')
wr(e[,.(n_tests=.N,n_BH05=sum(fdr<.05),n_genes=uniqueN(gene[gene!=''])),by=.(modality,disease_id,contrast,n1,n0)],'summary.tsv')
