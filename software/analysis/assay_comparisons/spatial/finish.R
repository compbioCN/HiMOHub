suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
rd=function(n)fread(n,sep='\t',quote='',na.strings=NULL,colClasses=list(character='disease_id'))
wr=function(x,n)fwrite(x,n,sep='\t',na='',quote=FALSE)
a=rd('rna.tsv.gz');m=rd('if_effects.tsv');s=rd('renal_batch0.tsv.gz');a=rbind(a,m)
stopifnot(all(is.finite(unlist(a[,.(effect,se,lo,hi,p,fdr)]))),all(a$lo<=a$effect & a$hi>=a$effect), !anyDuplicated(a[,.(contrast,feature)]),max(a[,max(abs(fdr-p.adjust(p,'BH'))),by=contrast]$V1)<1e-8)
wr(a,'evidence.tsv.gz')
wr(a[,.(n1=n1[1],n0=n0[1],n_tests=.N,n_BH05=sum(fdr<.05),n_genes=uniqueN(gene[gene!='']),project=project[1],unit=unit[1],grade=grade[1]),by=.(modality,disease_id,contrast)],'summary.tsv')
b=merge(a,s,by=c('contrast','feature'))
z=b[,.(tested_both=.N,n1=n1.x[1],n0=n0.x[1],batch0_n1=n1.y[1],batch0_n0=n0.y[1],spearman=cor(effect.x,effect.y,method='spearman'),primary_q05=sum(fdr.x<.05),same_sign_q05=sum(fdr.x<.05&effect.x*effect.y>0),both_q05_same_sign=sum(fdr.x<.05&fdr.y<.05&effect.x*effect.y>0)),by=contrast]
wr(z,'sensitivity.tsv')
q=a[,.(contrast,feature,p)];q[,BH_all:=p.adjust(p,'BH')];wr(q,'global_BH.tsv.gz')
k=a[project=='GEO/GSE294965' & contrast=='GSE294965_SLE_vs_Cntrl_Glomerular' & gene!='']
h=a[project=='GEO/GSE263909' & gene!='']
ab=merge(k,h,by='gene',suffixes=c('_Xenium','_DSP'));ab[,direction:=sign(effect_Xenium*effect_DSP)];wr(ab,'LN_glomerulus.tsv')
print(a[,.(n=.N,q=sum(fdr<.05)),by=project])
cat('all',nrow(a),uniqueN(a$contrast),sum(a$fdr<.05),sum(q$BH_all<.05),'cross-study',nrow(ab),sum(ab$direction>0),sum(ab$direction>0 & ab$fdr_Xenium<.05&ab$fdr_DSP<.05),'\n')
