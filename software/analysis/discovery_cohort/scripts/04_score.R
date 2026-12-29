suppressPackageStartupMessages({library(data.table);library(matrixStats)})
setDTthreads(2);set.seed(20261217);options(warn=1,stringsAsFactors=FALSE)
tab=function(x)fread(x,sep='\t',data.table=FALSE,na.strings=c('','NA'))
wr=function(x,n)fwrite(x,paste0('results/',n,'.tsv'),sep='\t',quote=FALSE,na='')
jobs=tab('design/analyses.tsv')
panel=tab('design/frozen_panel.tsv')
stopifnot(nrow(panel)>=5,!anyDuplicated(panel$symbol),all(abs(panel$direction)==1))
readj=function(j)readRDS(file.path('results',j,'normalized.rds'))
ps=jobs$job[jobs$model=='ps']
common=Reduce(intersect,lapply(ps,function(j)na.omit(readj(j)$symbol)))
score=function(m,universe=NULL){
 i=!is.na(m$symbol)&m$symbol!=''
 if(length(universe))i=i&m$symbol%in%universe
 x=m$expression[i,,drop=FALSE];sym=m$symbol[i];stopifnot(!anyDuplicated(sym))
 s=match(panel$symbol,sym);ix=which(!is.na(s))
 if(length(ix)<5||length(ix)/nrow(panel)<.70)return(list(value=rep(NA_real_,ncol(x)),n=length(ix),ids=ix))
 # Exact midranks at the candidate genes. Equal signed weights on observed members.
 r=apply(x,2,function(z)rank(z,ties.method='average')[s[ix]])
 value=100*colMeans(((r-.5)/nrow(x)-.5)*panel$direction[ix])
 list(value=value,n=length(ix),ids=ix)
}
sc=list();coverage=list();contrast=list();qcl=list();genehits=list()
for(j in jobs$job){
 m=readj(j);d=m$samples;ss=score(m);d$score=ss$value;d$common_score=if(j%in%ps)score(m,common)$value else NA_real_
 q=tab(file.path('results',j,'sample_qc.tsv'));stopifnot(identical(d$sample_id,q$sample_id))
 d$review=q$review;qcl[[j]]=q
 coverage[[j]]=data.frame(job=j,n_panel=nrow(panel),n_found=ss$n,proportion=ss$n/nrow(panel),available=as.integer(all(is.finite(ss$value))),common_n=if(j%in%ps)sum(panel$symbol%in%common) else NA_integer_,missing=paste(setdiff(panel$symbol,panel$symbol[ss$ids]),collapse='|'))
 sc[[j]]=d
 cf=tab(file.path('results',j,'contrasts.tsv'));contrast[[j]]=cf
 for(h in seq_len(nrow(cf))){
  z=tab(file.path('results',j,paste0(cf$term[h],'.tsv.gz')));u=z[match(panel$symbol,z$symbol),c('effect','se','lo','hi','p','fdr')]
  genehits[[cf$contrast[h]]]=data.frame(contrast=cf$contrast[h],symbol=panel$symbol,direction=panel$direction,u)
 }
 cat(j,ss$n,'/',nrow(panel),'genes\n')
}
wr(rbindlist(coverage),'coverage');wr(rbindlist(sc),'individual_scores');wr(rbindlist(qcl),'all_sample_qc');wr(rbindlist(contrast),'contrasts');wr(rbindlist(genehits),'marker_evidence')
if(any(!is.finite(rbindlist(sc)$score)))message('Some sets below coverage threshold, no inferential estimates for those subsets.')
# HC3 inference on one score or one difference per participant.
hc=function(y,x,term){
 stopifnot(nrow(x)==length(y),all(is.finite(y)),qr(x)$rank==ncol(x),term%in%colnames(x))
 i=match(term,colnames(x));a=solve(crossprod(x));b=a%*%crossprod(x,y)
 h=rowSums((x%*%a)*x);u=c(y-x%*%b)/(1-h)
 v=a%*%crossprod(x*u)%*%a
 se=unname(sqrt(v[i,i]));est=unname(b[i,1]);df=nrow(x)-ncol(x);delta=qt(.975,df)*se
 c(estimate=est,se=se,lo=est-delta,hi=est+delta,p=2*pt(-abs(est/se),df))
}
fitstats=list()
emit=function(j,nm,fam,co,n1,n0=0,total=n1+n0){
 k=paste0(j,'__',nm);stopifnot(is.null(fitstats[[k]]))
 fitstats[[k]]<<-data.frame(contrast=k,job=j,term=nm,family=fam,n1=n1,n0=n0,n_fit=total,as.list(co),row.names=NULL)
}
paired=function(d,t1,t0,field='score'){
 a=d[d$time==t0,];b=d[d$time==t1,];stopifnot(!anyDuplicated(a$subject),!anyDuplicated(b$subject),setequal(a$subject,b$subject))
 b=b[match(a$subject,b$subject),];stopifnot(all(a$arm==b$arm))
 data.frame(subject=a$subject,arm=a$arm,pre=a[[field]],change=b[[field]]-a[[field]],same_joint=a$same_joint,review=pmax(a$review,b$review),pasi0=as.numeric(a$pasi),pasi1=as.numeric(b$pasi))
}
meanfit=function(x)hc(x,matrix(1,nrow=length(x),ncol=1,dimnames=list(NULL,'change')),'change')
for(j in jobs$job){
 d=sc[[j]];model=jobs$model[jobs$job==j];role=jobs$role[jobs$job==j]
 if(!all(is.finite(d$score)))next
 if(model%in%c('cross','skin','airway','oral')){
  X=cbind(intercept=1,case=as.numeric(d$arm=='case'))
  if(model%in%c('skin','airway','oral'))X=cbind(X,male=as.numeric(d$sex=='M'))
  if(model%in%c('airway','oral'))X=cbind(X,age=as.numeric(d$age)-mean(as.numeric(d$age)))
  if(model=='oral')X=cbind(X,gingivitis=as.numeric(d$arm=='gingivitis'),batch=as.numeric(d$batch=='B'))
  emit(j,'case_control',role,hc(d$score,X,'case'),sum(d$arm=='case'),sum(d$arm=='control'),nrow(d))
  if(model=='oral')emit(j,'gingivitis_control',role,hc(d$score,X,'gingivitis'),12,12,nrow(d))
 }
 if(model=='site'){
  tab1=tapply(d$score,list(d$subject,d$arm),mean)
  u=tab1[,'case']-tab1[,'control']
  emit(j,'affected_reference',role,meanfit(u),length(u))
 }
 if(model=='ra'){
  a=paired(d,'post','pre')
  emit(j,'post_pre','treatment',meanfit(a$change),nrow(a))
  b=subset(a,same_joint=='1');emit(j,'same_joint','sensitivity',meanfit(b$change),nrow(b))
  for(arm in unique(a$arm)){b=a$change[a$arm==arm];emit(j,arm,'tx_arms',meanfit(b),length(b))}
 }
 if(model=='uc'){
  a=paired(d,'6','0');g=as.numeric(a$arm=='golimumab')
  x=cbind(intercept=1,drug=g)
  emit(j,'time_by_drug','treatment',hc(a$change,x,'drug'),sum(g),sum(1-g))
  for(arm in unique(a$arm)){b=a$change[a$arm==arm];emit(j,arm,'tx_arms',meanfit(b),length(b))}
  stem=tab('evidence/uc_cel_stems.tsv')
  st=stem$cel_stem[match(d$sample_id,stem$sample_id)];z=model.matrix(~factor(st))[, -1,drop=FALSE]
  mk=function(t)z[d$time==t,,drop=FALSE][match(a$subject,d$subject[d$time==t]),,drop=FALSE]
  emit(j,'stem_adjusted','sensitivity',hc(a$change,cbind(x,mk('6')-mk('0')),'drug'),sum(g),sum(1-g))
 }
 if(model=='ps')for(w in c('1','12')){
  a=paired(d,w,'0')
  for(arm in unique(a$arm)){
   b=a$change[a$arm==arm];emit(j,paste0(arm,'_week',w),if(role=='replication')'skin_repeat' else 'skin_blood',meanfit(b),length(b))
  }
 }
}
scores=rbindlist(fitstats);scores[,q_family:=p.adjust(p,'BH'),by=family]
scores[family=='discovery',c('p','q_family'):=list(NA_real_,NA_real_)]
wr(scores,'score_effects')
# Clinical ranks by treatment and cohort, no pooling medication groups.
links=list();pasi=list()
for(field in c('score','common_score')){
 changes=list()
 for(j in ps){
  d=sc[[j]]
  if(!all(is.finite(d[[field]])))next
  a=paired(d,'1','0',field);b=paired(d,'12','0',field)
  stopifnot(identical(a$subject,b$subject))
  a$improve=a$pasi0-b$pasi1
  changes[[j]]=a
  if(field=='score')for(arm in unique(a$arm)){
   g=a[a$arm==arm,];x=cbind(intercept=1,early=g$change,baseline=g$pre,pasi0=g$pasi0)
   fit=hc(g$improve,x,'early')
   pasi[[paste(j,arm)]]=data.frame(job=j,arm=arm,n=nrow(g),as.list(fit))
  }
 }
 if(!all(c('PSO_tx_skin','PSO_tx_blood')%in%names(changes)))next
 a=changes$PSO_tx_skin;b=changes$PSO_tx_blood
 b=b[match(a$subject,b$subject),];stopifnot(identical(a$subject,b$subject),all(a$arm==b$arm),all(a$pasi0==b$pasi0))
 if(field=='score')wr(data.frame(subject=a$subject,arm=a$arm,skin=a$change,blood=b$change,baseline_PASI=a$pasi0,PASI_improvement=a$improve),'skin_blood_changes')
 for(arm in unique(a$arm)){
  ix=which(a$arm==arm);x=a$change[ix];y=b$change[ix]
  ct=cor.test(x,y,method='spearman',exact=FALSE)
  z=replicate(5000,{i=sample.int(length(ix),replace=TRUE);cor(x[i],y[i],method='spearman')})
  ci=quantile(z,c(.025,.975),names=FALSE)
  links[[paste(arm,field)]]=data.frame(arm=arm,panel=field,n=length(ix),rho=unname(ct$estimate),lo=ci[1],hi=ci[2],p=ct$p.value)
 }
}
if(length(links)){z=rbindlist(links);z[,q:=p.adjust(p,'BH'),by=panel];wr(z,'skin_blood_correlation');print(z)}
if(length(pasi)){z=rbindlist(pasi);z[,q:=p.adjust(p,'BH')];wr(z,'pasi_models');print(z)}
