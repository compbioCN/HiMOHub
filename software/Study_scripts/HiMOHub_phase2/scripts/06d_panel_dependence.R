# Post hoc. All four panels use the original tested universe. Recompute membership
# before looking at follow-up scores. No hypothesis tests or model selection.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
d=fread("results/discovery_universe.tsv.gz")
ids=c("UC_colon","RA_synovium","PSO_lesion")
panels=lapply(c("none",ids),function(omit){
 keep=setdiff(ids,omit)
 e=as.matrix(d[,paste0(keep,"_effect"),with=FALSE])
 q=as.matrix(d[,paste0(keep,"_fdr"),with=FALSE])
 ok=(rowSums(e>=.5)==length(keep)|rowSums(e<= -.5)==length(keep)) & rowSums(q<.05)==length(keep)
 data.table(omitted=omit,symbol=d$symbol[ok],direction=sign(e[ok,1]))
})
base=fread("design/frozen_panel.tsv")
stopifnot(identical(panels[[1]]$symbol,base$symbol),all(panels[[1]]$direction==base$direction))
fwrite(rbindlist(panels),"results/reselected_panels.tsv",sep="\t")
effects=fread("results/score_effects.tsv")
jobs=c("PSO_tx_skin","PSO_tx_blood","PSO_tx_repeat","RA_tx","UC_tx","PD_sites","PD_RNA","PD_RNA_2")
out=list()
for (j in jobs){
 m=readRDS(file.path("results",j,"normalized.rds"))
 s=m$samples
 use=which(!is.na(m$symbol)&m$symbol!="")
 sy=m$symbol[use]
 stopifnot(!anyDuplicated(sy),identical(s$sample_id,colnames(m$expression)))
 ranks=apply(m$expression[use,,drop=FALSE],2,rank,ties.method="average")
 target=effects[job==j & (grepl("_week12$",term)|term%in%c("post_pre","time_by_drug","affected_reference","case_control"))]
 for (p in panels){
   ix=match(p$symbol,sy)
   ok=which(!is.na(ix))
   score=100*colMeans(((ranks[ix[ok],,drop=FALSE]-.5)/length(sy)-.5)*p$direction[ok])
   for(k in seq_len(nrow(target))){
     term=target$term[k]
     if (term=="case_control"){
       X=cbind(1,as.integer(s$arm=="case"))
       if(j=="PD_RNA")X=cbind(X,s$sex=="M",as.numeric(s$age)-mean(as.numeric(s$age)),s$arm=="gingivitis",s$batch=="B")
       beta=lm.fit(X,score)$coefficients[2]
     }else if(term=="affected_reference"){
       av=tapply(score,list(s$subject,s$arm),mean)
       beta=mean(av[,"case"]-av[,"control"])
     }else{
       a=which(s$time%in%c("0","pre"))
       b=which(s$time%in%c("6","12","post"))
       b=b[match(s$subject[a],s$subject[b])]
       stopifnot(length(a)==length(b),all(s$arm[a]==s$arm[b]),!anyDuplicated(s$subject[a]))
       diff=score[b]-score[a]
       arm=s$arm[a]
       beta=if(j=="UC_tx") mean(diff[arm=="golimumab"])-mean(diff[arm=="placebo"]) else if(j=="RA_tx") mean(diff) else mean(diff[arm==sub("_week12$","",term)])
     }
     if(p$omitted[1]=="none")stopifnot(abs(beta-target$estimate[k])<1e-9)
     eligible=length(ok)>=5 && length(ok)>=.7*nrow(p)
     out[[length(out)+1]]=data.table(contrast=target$contrast[k],omitted=p$omitted[1],n_selected=nrow(p),n_found=length(ok),
       proportion=length(ok)/nrow(p),eligible=as.integer(eligible),estimate=if(eligible) unname(beta) else NA_real_)
   }
 }
}
z=rbindlist(out)
stopifnot(nrow(z)==44)
fwrite(z,"results/panel_dependence.tsv",sep="\t",na="")
print(z[,.(size=unique(n_selected),eligible=sum(eligible),min_coverage=min(proportion)),by=omitted])
print(dcast(z,contrast~omitted,value.var="estimate"))
