suppressPackageStartupMessages({library(limma);library(edgeR)})
input=if(length(commandArgs(trailingOnly=TRUE)))commandArgs(trailingOnly=TRUE)[1]else "extra_models.tsv"
d=read.delim(input,colClasses="character")
d=d[!grepl("^x259_",d$cid),]
dir.create("tests",showWarnings=FALSE)
one=function(i){
  r=d[i,];k=r$key
  of=file.path('tests',paste0(k,'.de.tsv.gz'))
  out=file.path("tests",paste0(k,'.summary.tsv'))
  if (file.exists(out) && (file.exists(of) || read.delim(out)$genes[1]==0)) return(read.delim(out))
  path=file.path("matrices",r$cid)
  f=file.path(path,r$cluster)
  s=read.delim(paste0(f,'.donors'),colClasses=c('integer','integer','character','integer'))
  X=if(r$paired=='1')model.matrix(~group+factor(donor),data=s)else model.matrix(~group,data=s)
  stopifnot(qr(X)$rank==ncol(X),nrow(s)-ncol(X)>=4,all(X[,2]==s$group))
  write.table(X,paste0(f,'.design'),sep='\t',row.names=FALSE,quote=FALSE)
  g=read.delim(file.path(path,"genes.tsv"),colClasses="character",na.strings="")$gene
  y=matrix(readBin(paste0(f,'.bin'),integer(),nrow(X)*length(g),size=4,endian="little"),nrow=length(g),dimnames=list(g,NULL))
  stopifnot(all(colSums(y)>=10000),all(y>=0))
  a=DGEList(y)
  keep=filterByExpr(a,group=s$group)
  result=data.frame(key=k,genes=0,hits=0)
  if(sum(keep)>=30){
   a=a[keep,,keep.lib.sizes=FALSE]
   if (all(colSums(a$counts)>0)){
    a=calcNormFactors(a,method="TMM")
    v=voom(a,design=X,plot=FALSE)
    fit=eBayes(lmFit(v,X))
    tt=topTable(fit,coef=2,number=Inf,confint=TRUE,sort.by='P')
    stopifnot(all(is.finite(tt$P.Value)),all(is.finite(tt$logFC)),all(is.finite(tt$adj.P.Val)))
    con=gzfile(paste0(of,'.tmp'),'wt',compression=1)
    write.table(data.frame(gene=rownames(tt),tt),con,sep='\t',quote=FALSE,row.names=FALSE)
    close(con)
    stopifnot(file.rename(paste0(of,'.tmp'),of))
    saveRDS(list(samples=a$samples,prior=fit$df.prior,s2=fit$s2.prior),paste0(f,'.fit.rds'))
    result$genes=nrow(tt);result$hits=sum(tt$adj.P.Val<.05)
   }
  }
  write.table(result,paste0(out,'.tmp'),sep='\t',row.names=FALSE,quote=FALSE)
  stopifnot(file.rename(paste0(out,'.tmp'),out))
  result
}
res=parallel::mclapply(seq_len(nrow(d)),one,mc.cores=4,mc.preschedule=FALSE)
errs=which(sapply(res,inherits,'try-error'))
if(length(errs)) {print(d[errs,]); print(res[errs[1]]);stop('model failure')}
dt=merge(d,do.call(rbind,res),by='key')
if(input=="extra_models.tsv"){write.table(dt,'extra_de.tsv.tmp',sep='\t',quote=FALSE,row.names=FALSE)
stopifnot(file.rename('extra_de.tsv.tmp','extra_de.tsv'))}
print(colSums(dt[,c("genes","hits")]))
