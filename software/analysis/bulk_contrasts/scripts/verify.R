suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
loadt=function(f)fread(f,quote='',sep='\t',colClasses='character',na.strings=NULL)
d=loadt('atlas/contrasts.tsv');q=loadt('atlas/coverage.tsv')[pass70=='1'];e=loadt('atlas/effects.tsv')
tmp=Sys.getenv('S5');ss=loadt(file.path(tmp,'model_units.tsv'))
r=list()
for(k in d$idx){
 M=ss[idx==k];g=q[idx==k];R=e[idx==k];if(!nrow(g))next
 x=fread(file.path(tmp,'out',paste0(k,'.tsv')),sep='\t',check.names=FALSE)
 A=as.matrix(x[match(M$sample,x$sample),-1,with=FALSE])
 cov=d[idx==k,covariates];M[,id:=fifelse(pair!='',pair,fifelse(patient!='',patient,sample))]
 arm=M$arm;grp=paste(arm,M$id)
 A=rowsum(A,grp,reorder=F)/as.numeric(table(factor(grp,levels=unique(grp))))
 M=M[!duplicated(grp)];A=scale(A)
 S=sapply(g$genes,function(h)rowMeans(A[,strsplit(h,',',fixed=T)[[1]],drop=F]))
 if(cov=='pair'){
  ix=M$arm=='case';k0=match(M$id[ix],M$id[!ix])
  dd=S[ix,,drop=F]-S[!ix,,drop=F][k0,,drop=F]
  b=colMeans(dd);se=apply(dd,2,sd)/sqrt(nrow(dd));df=nrow(dd)-1
 }else{
  X=cbind(1,as.numeric(M$arm=='case'))
  if(cov!='none')for(v in strsplit(cov,'+',fixed=T)[[1]]){
   a=M[[v]]
   if(v%in%c('age','packyears'))X=cbind(X,as.numeric(a))else X=cbind(X,model.matrix(~factor(a))[,-1,drop=F])
  }
  fit=lm.fit(X,S);b=as.matrix(fit$coefficients)[2,]
  inv=solve(crossprod(X));influence=X%*%inv
  se=sqrt(colSums((as.matrix(fit$residuals)*(influence[,2]/(1-rowSums(X*influence))))^2))
  df=fit$df.residual
 }
 p=2*pt(-abs(b/se),df)
 r[[k]]=data.frame(idx=k,program=g$program,db=abs(b-as.numeric(R$effect)),ds=abs(se-as.numeric(R$se)),dp=abs(p-as.numeric(R$p)),p=p)
}
o=rbindlist(r);a=abs(p.adjust(o$p,'BH')-as.numeric(e$q));stopifnot(nrow(o)==nrow(e),max(o$db,o$ds,o$dp,a)<1e-7)
fwrite(o[,.(tests=.N,beta_max=max(db),se_max=max(ds),p_max=max(dp),q_max=max(a))],file='report/independent_R.tsv',sep='\t')
