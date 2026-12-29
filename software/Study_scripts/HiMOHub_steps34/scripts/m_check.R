source('scripts/fit.R')
old=fread(cmd="gzip -dc ../HiMOHub_phase3_final/methyl/evidence.tsv.gz",quote='')
items=rbindlist(lapply(list.files("methyl/models",pattern="[.]summary$",full.names=T),function(k)fread(k,colClasses=c(disease_id="character"),quote="")))
stopifnot(nrow(items)==43,!anyDuplicated(items$contrast))
setorder(items,contrast)
items[,modality:='DNA_methylation']
wr(items,'methyl/summary.tsv')
rr=function(k)fread(cmd=paste('gzip -dc',file.path('methyl/models',paste0(k,'.tsv.gz'))),quote='')
res=list()
for(k in items$contrast){
 x=rr(k)
 stopifnot(nrow(x)==items[contrast==k,tested],sum(x$fdr<.05)==items[contrast==k,q05],max(abs(x$fdr-p.adjust(x$p,'BH')))<1e-9,all(is.finite(x$se)),!anyDuplicated(x$probe))
 q=unique(old[contrast==k,.(probe,effect,p)])
 y=merge(x,q,by='probe')
 if(nrow(y)>0)res[[k]]=data.table(contrast=k,old=nrow(q),matched=nrow(y),sign_agree=sum(sign(y$effect.x)==sign(y$effect.y)),max_abs_difference=max(abs(y$effect.x-y$effect.y)))
}
wr(rbindlist(res),'methyl/check.tsv')
a=rr("GSE173081_GPL21145")
b=rr("GSE267170_GPL21145")
m=fread('methyl/autosome.tsv',quote='')
x=merge(merge(a,b,by='probe',suffixes=c('_173081','_267170')),m,by='probe')
x[,p_repl:=ifelse(effect_173081*effect_267170>0,pmax(p_173081,p_267170),1)]
x[,q_repl:=p.adjust(p_repl,'BH')]
setorder(x,q_repl,p_repl)
wr(x,"methyl/gingiva.tsv.gz")
y=fread('../HiMOHub_phase3_final/methyl/gingiva.tsv')
print(items[,.(models=.N,projects=uniqueN(project),tests=sum(tested),sig=sum(q05))])
print(x[,.(common=.N,rep=sum(q_repl<.05),sign=sum(p_repl<1),old51=sum(probe%in%y[bh<.05,probe]&q_repl<.05))])
print(x[1:5,.(probe,symbol,q_repl)])
