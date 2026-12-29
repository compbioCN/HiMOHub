suppressPackageStartupMessages({library(limma);library(data.table)})
setDTthreads(1)
args=commandArgs(TRUE)
root=args[1]
meta=fread(paste0(root,'.samples.tsv'),sep='\t',colClasses='character')
probes=readLines(paste0(root,'.probes.txt'))
X=cbind(intercept=1,arm=as.integer(meta$arm))
if(meta$adjust[1]=='pair'){
  X=cbind(X,model.matrix(~factor(meta$pair))[, -1, drop=FALSE])
  stopifnot(all(table(meta$pair,meta$arm)==1))
}else{
  age=as.numeric(meta$age)
  X=cbind(X,model.matrix(~factor(meta$sex))[, -1, drop=FALSE],age-mean(age))
  if(meta$adjust[1]=='sex+age+chip+row+column'){
    X=cbind(X,model.matrix(~factor(meta$chip)+factor(meta$row)+factor(meta$column))[, -1,drop=FALSE])
  }
}
stopifnot(nrow(X)-ncol(X)>=3,qr(X)$rank==ncol(X))
Y=matrix(readBin(paste0(root,'.f64'),'double',n=length(probes)*nrow(meta),size=8),ncol=nrow(meta),byrow=TRUE)
stopifnot(nrow(Y)==length(probes),all(is.finite(Y)))
sel=matrixStats::rowSds(Y)>1e-6
fit=eBayes(lmFit(Y[sel,,drop=FALSE],X),robust=TRUE)
a=data.table(probe=probes[sel],effect=fit$coefficients[,2],se=fit$stdev.unscaled[,2]*sqrt(fit$s2.post),p=fit$p.value[,2],fdr=p.adjust(fit$p.value[,2],method='BH'))
fwrite(a,paste0(root,'.tsv.gz'),sep='\t')
